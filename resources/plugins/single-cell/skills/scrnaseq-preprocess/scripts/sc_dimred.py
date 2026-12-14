#!/usr/bin/env python3
"""sc_dimred: Normalization, HVG selection, scaling, PCA, neighbor graph, UMAP & t-SNE.

Follows NBIS workshop-scRNAseq Lab 02 (scanpy_02_dimred):
  1. Restore raw counts from `layers["counts"]` if present.
  2. Library-size normalize (`sc.pp.normalize_total`) + `sc.pp.log1p`.
  3. Snapshot unscaled log-normalized values to `layers["lognorm"]` and `adata.raw`.
  4. Select highly variable genes (`seurat_v3` on counts layer, or `seurat` / `cell_ranger`).
  5. Optional covariate regression (`sc.pp.regress_out`) + Z-score scaling (`max_value=10`).
  6. Compute PCA on HVGs, neighbor graph, UMAP, and optional t-SNE.
  7. Export PCA scree/elbow plot, HVG dispersion plot, and UMAP/t-SNE QC embeddings.
"""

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
    load_adata,
    parse_list_opt,
    redirect_to_stderr,
    save_adata,
    save_fig,
)


def _run_pca_compat(adata, n_comps: int, seed: int) -> None:
    import scanpy as sc

    sig = inspect.signature(sc.tl.pca)
    solver = "arpack" if n_comps < min(adata.n_obs, adata.n_vars) - 1 else "auto"
    kwargs: dict = {"n_comps": n_comps, "svd_solver": solver, "random_state": seed}
    if "highly_variable" in adata.var.columns and int(adata.var["highly_variable"].sum()) >= n_comps:
        if "mask_var" in sig.parameters:
            kwargs["mask_var"] = "highly_variable"
        elif "use_highly_variable" in sig.parameters:
            kwargs["use_highly_variable"] = True
    sc.tl.pca(adata, **kwargs)


@click.command()
@click.option("--input", "input_path", required=True, help="Input QC-filtered .h5ad path.")
@click.option("--output", "output_path", default=None, help="Output .h5ad path with PCA/neighbors/UMAP.")
@click.option("--output_dir", default=None, help="Directory for dimensionality reduction plots & HVG table.")
@click.option("--scale_factor", type=float, default=10000.0, show_default=True, help="Library-size normalization target sum.")
@click.option("--n_top_genes", type=int, default=2000, show_default=True, help="Number of highly variable genes.")
@click.option(
    "--hvg_flavor",
    type=click.Choice(["seurat_v3", "seurat", "cell_ranger"]),
    default="seurat_v3",
    show_default=True,
    help="HVG selection flavor (seurat_v3 runs on raw counts layer).",
)
@click.option("--batch_key", default=None, help="Optional batch column for batch-aware HVG selection and UMAP coloring.")
@click.option("--regress_vars", multiple=True, help="Optional obs covariates to regress out before scaling (e.g. total_counts,pct_counts_mt).")
@click.option("--n_pcs", type=int, default=30, show_default=True, help="Number of principal components to compute.")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="Number of neighbors for k-NN graph.")
@click.option("--run_tsne", is_flag=True, default=False, help="Also compute t-SNE embedding.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed for PCA/UMAP/t-SNE.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    scale_factor: float,
    n_top_genes: int,
    hvg_flavor: str,
    batch_key: str | None,
    regress_vars: tuple[str, ...],
    n_pcs: int,
    n_neighbors: int,
    run_tsne: bool,
    seed: int,
) -> None:
    """Normalize, select HVGs, scale, run PCA, neighbor graph, UMAP, and optional t-SNE."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    regress_list = parse_list_opt(regress_vars)

    info(f"Loading {input_path}")
    adata = load_adata(input_path)
    if adata.n_obs < 4 or adata.n_vars < 4:
        raise ValueError(f"sc_dimred requires >= 4 cells and >= 4 genes (got {adata.n_obs} x {adata.n_vars}).")
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    else:
        if infer_value_semantics(adata.X) == "scaled_or_centered":
            raise ValueError("sc_dimred requires non-negative counts/expression, but input X is scaled/negative and has no layers['counts'].")
        adata.layers["counts"] = adata.X.copy()

    n_hvg = min(n_top_genes, adata.n_vars)
    use_batch = batch_key if (batch_key and batch_key in adata.obs.columns and adata.obs[batch_key].nunique() > 1) else None
    notes: list[str] = []

    with redirect_to_stderr():
        # 1. HVG on raw counts if seurat_v3
        effective_flavor = hvg_flavor
        if hvg_flavor == "seurat_v3":
            try:
                sc.pp.highly_variable_genes(
                    adata,
                    layer="counts",
                    n_top_genes=n_hvg,
                    flavor="seurat_v3",
                    batch_key=use_batch,
                )
            except Exception as exc:  # noqa: BLE001
                notes.append(f"seurat_v3 HVG fallback to seurat ({exc})")
                effective_flavor = "seurat"

        # 2. Library-size normalization + log1p + unscaled lognorm snapshot
        sc.pp.normalize_total(adata, target_sum=scale_factor)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()
        adata.raw = adata.copy()

        if effective_flavor != "seurat_v3":
            sc.pp.highly_variable_genes(
                adata,
                n_top_genes=n_hvg,
                flavor=effective_flavor,
                batch_key=use_batch,
            )

        # 3. Optional covariate regression + Z-score scaling
        valid_regress = [v for v in regress_list if v in adata.obs.columns]
        if valid_regress:
            info(f"Regressing out covariates: {', '.join(valid_regress)}")
            sc.pp.regress_out(adata, valid_regress)
            notes.append(f"Regressed out: {', '.join(valid_regress)}")

        sc.pp.scale(adata, max_value=10)

        # 4. PCA
        max_pcs = max(2, min(n_pcs, adata.n_obs - 1, adata.n_vars - 1))
        info(f"Running PCA (n_pcs={max_pcs})")
        _run_pca_compat(adata, n_comps=max_pcs, seed=seed)

        # 5. Neighbor graph + UMAP (+ optional t-SNE)
        k_nn = max(2, min(n_neighbors, adata.n_obs - 1))
        sc.pp.neighbors(adata, n_neighbors=k_nn, n_pcs=max_pcs, use_rep="X_pca", random_state=seed)
        sc.tl.umap(adata, random_state=seed)
        if run_tsne:
            perplexity = max(5, min(30, (adata.n_obs - 1) // 3))
            sc.tl.tsne(adata, n_pcs=max_pcs, use_rep="X_pca", perplexity=perplexity, random_state=seed)

    var_ratio = np.asarray(adata.uns["pca"]["variance_ratio"], dtype=np.float64)
    cum_var = np.cumsum(var_ratio)

    figures: list[str] = []
    tables: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)

        # Elbow / scree plot
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
        pcs = np.arange(1, len(var_ratio) + 1)
        ax1.plot(pcs, var_ratio * 100.0, "o-", color="#2B6CB0", markersize=4)
        ax1.set_xlabel("Principal Component")
        ax1.set_ylabel("Variance Explained (%)")
        ax1.set_title("PCA Scree / Elbow Plot")

        ax2.plot(pcs, cum_var * 100.0, "o-", color="#2F855A", markersize=4)
        ax2.set_xlabel("Principal Component")
        ax2.set_ylabel("Cumulative Variance (%)")
        ax2.set_title("Cumulative Variance Explained")
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "pca_elbow.png"))

        # UMAP overview colored by available QC / batch columns
        color_cols = [
            c
            for c in (use_batch, "n_genes_by_counts", "total_counts", "pct_counts_mt", "phase")
            if c and c in adata.obs.columns
        ]
        if not color_cols:
            color_cols = None
        with redirect_to_stderr():
            plt.close("all")
            sc.pl.umap(adata, color=color_cols, ncols=2, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "umap_overview.png"))
            if run_tsne and "X_tsne" in adata.obsm:
                plt.close("all")
                sc.pl.tsne(adata, color=color_cols, ncols=2, show=False)
                figures.append(save_fig(plt.gcf(), out_dir / "tsne_overview.png"))

        # HVG table
        hvg_df = adata.var[adata.var["highly_variable"]].copy()
        hvg_df.insert(0, "gene", hvg_df.index.astype(str))
        hvg_path = out_dir / "highly_variable_genes.tsv"
        hvg_df.to_csv(hvg_path, sep="\t", index=False, encoding="utf-8")
        tables.append(str(hvg_path))

    saved = save_adata(adata, output_path) if output_path else None
    top_hvgs = list(adata.var_names[adata.var["highly_variable"]][:20].astype(str))

    result = {
        "input": input_path,
        "output": saved,
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "scale_factor": float(scale_factor),
        "hvg_flavor": effective_flavor,
        "n_hvgs": int(adata.var["highly_variable"].sum()),
        "top_hvgs": top_hvgs,
        "n_pcs": int(max_pcs),
        "pca_variance_ratio_top10": [round(float(v), 5) for v in var_ratio[:10]],
        "pca_cumulative_variance": round(float(cum_var[-1]), 4),
        "n_neighbors": int(k_nn),
        "embeddings": [k for k in ("X_pca", "X_umap", "X_tsne") if k in adata.obsm],
        "notes": notes,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_dimred", input_path=input_path)


if __name__ == "__main__":
    main()
