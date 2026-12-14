#!/usr/bin/env python3
"""st_preprocess: Normalize, HVG, PCA, expression k-NN, Leiden clustering, UMAP, and spatial neighbor graph."""

from __future__ import annotations

import inspect
import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    configure_matplotlib,
    emit,
    handle_errors,
    infer_value_semantics,
    info,
    load_spatial_adata,
    parse_float_list,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
    save_fig,
)


def _run_leiden_compat(adata, resolution: float, key_added: str, seed: int) -> None:
    import scanpy as sc

    sig = inspect.signature(sc.tl.leiden)
    kwargs: dict = {"resolution": resolution, "key_added": key_added, "random_state": seed}
    if "flavor" in sig.parameters:
        kwargs["flavor"] = "igraph"
        kwargs["n_iterations"] = 2
        kwargs["directed"] = False
    sc.tl.leiden(adata, **kwargs)


@click.command()
@click.option("--input", "input_path", required=True, help="Input QC-filtered spatial .h5ad.")
@click.option("--output", "output_path", default=None, help="Output processed .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for UMAP and spatial cluster plots.")
@click.option("--scale_factor", type=float, default=10000.0, show_default=True, help="Library-size normalization target sum.")
@click.option("--n_top_genes", type=int, default=2000, show_default=True, help="Number of highly variable genes.")
@click.option("--n_pcs", type=int, default=30, show_default=True, help="Number of principal components.")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="Expression k-NN neighbors.")
@click.option("--spatial_neighbors", type=int, default=6, show_default=True, help="Spatial adjacency neighbors (6 for Visium hex grid).")
@click.option("--resolutions", multiple=True, help="Leiden clustering resolution(s), e.g. 0.4,0.8 (default 0.5).")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    scale_factor: float,
    n_top_genes: int,
    n_pcs: int,
    n_neighbors: int,
    spatial_neighbors: int,
    resolutions: tuple[str, ...],
    seed: int,
) -> None:
    """Normalize, cluster, embed UMAP, and build the Squidpy spatial adjacency graph."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    import squidpy as sq

    res_list = parse_float_list(resolutions, [0.5])
    if any(r <= 0 for r in res_list):
        raise ValueError(f"Resolutions must be > 0, got {res_list}.")

    configure_matplotlib()
    adata, platform = load_spatial_adata(input_path)
    if adata.n_obs < 4 or adata.n_vars < 4:
        raise ValueError(f"st_preprocess requires >= 4 observations and >= 4 genes (got {adata.n_obs} x {adata.n_vars}).")

    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    else:
        if infer_value_semantics(adata.X) == "scaled_or_centered":
            raise ValueError("st_preprocess requires non-negative counts/expression, not scaled X without layers['counts'].")
        adata.layers["counts"] = adata.X.copy()

    n_hvg = min(n_top_genes, adata.n_vars)
    with redirect_to_stderr():
        sc.pp.normalize_total(adata, target_sum=scale_factor)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()
        adata.raw = adata.copy()
        sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat")
        sc.pp.scale(adata, max_value=10)

        max_pcs = max(2, min(n_pcs, adata.n_obs - 2, adata.n_vars - 2))
        sig_pca = inspect.signature(sc.tl.pca)
        pca_kw: dict = {"n_comps": max_pcs, "svd_solver": "arpack" if max_pcs < min(adata.n_obs, adata.n_vars) - 1 else "auto", "random_state": seed}
        if "mask_var" in sig_pca.parameters:
            pca_kw["mask_var"] = "highly_variable"
        elif "use_highly_variable" in sig_pca.parameters:
            pca_kw["use_highly_variable"] = True
        sc.tl.pca(adata, **pca_kw)
        sc.pp.neighbors(adata, n_neighbors=min(n_neighbors, adata.n_obs - 1), n_pcs=max_pcs, random_state=seed)
        sc.tl.umap(adata, random_state=seed)

        res_summary = []
        for r in res_list:
            key = f"leiden_{str(r).replace('.', '_')}"
            _run_leiden_compat(adata, resolution=r, key_added=key, seed=seed)
            vc = adata.obs[key].astype(str).value_counts().sort_index().to_dict()
            res_summary.append({"resolution": float(r), "key": key, "n_clusters": len(vc), "sizes": vc})
        adata.obs["leiden"] = adata.obs[res_summary[0]["key"]].copy()

        has_spatial_graph = False
        if "spatial" in adata.obsm:
            info(f"Building Squidpy spatial neighbor graph (n_neighs={spatial_neighbors})")
            sq.gr.spatial_neighbors(adata, n_neighs=min(spatial_neighbors, adata.n_obs - 1), coord_type="generic")
            has_spatial_graph = True

    figures: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        with redirect_to_stderr():
            plt.close("all")
            sc.pl.umap(adata, color="leiden", legend_loc="on data", show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "spatial_umap_clusters.png"))
        if "spatial" in adata.obsm:
            figures.append(plot_spatial_scatter(adata, "leiden", out_dir / "spatial_map_clusters.png", "Spatial Clusters (Leiden)"))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "platform": platform,
        "n_obs": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_hvgs": int(adata.var["highly_variable"].sum()),
        "n_pcs": int(max_pcs),
        "has_spatial_graph": has_spatial_graph,
        "resolutions": res_summary,
        "figures": figures,
    }
    emit(result, tool="st_preprocess", input_path=input_path)


if __name__ == "__main__":
    main()
