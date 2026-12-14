#!/usr/bin/env python3
"""sc_cluster: Graph-based clustering (Leiden/Louvain) across multiple resolutions.

Follows NBIS workshop-scRNAseq Lab 04 (scanpy_04_clustering):
  1. Uses `X_pca_integrated` if present (else `X_pca`) to build/verify the k-NN graph.
  2. Runs Leiden (default `flavor="igraph"`, `n_iterations=2`) across one or more resolutions.
  3. Computes silhouette scores per resolution to evaluate cluster separation.
  4. Computes cluster dendrogram (`sc.tl.dendrogram`) on the primary resolution.
  5. Exports multi-resolution UMAP grid, cluster size barplot, and `cluster_summary.tsv`.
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
    info,
    load_adata,
    parse_float_list,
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
@click.option("--input", "input_path", required=True, help="Input .h5ad with PCA/integrated embedding.")
@click.option("--output", "output_path", default=None, help="Output .h5ad path with cluster assignments.")
@click.option("--output_dir", default=None, help="Directory for UMAP grid and cluster summary table.")
@click.option("--resolutions", multiple=True, help="Clustering resolution(s), e.g. 0.4,0.6,0.8 (default: 0.4,0.8).")
@click.option("--primary_resolution", type=float, default=None, help="Resolution copied to obs['leiden'] (default: first resolution).")
@click.option("--use_rep", default=None, help="Embedding in obsm (default: X_pca_integrated if present else X_pca).")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="k-NN neighbors if graph needs recomputing.")
@click.option("--recompute_neighbors", is_flag=True, default=False, help="Force recomputing neighbor graph and UMAP.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    resolutions: tuple[str, ...],
    primary_resolution: float | None,
    use_rep: str | None,
    n_neighbors: int,
    recompute_neighbors: bool,
    seed: int,
) -> None:
    """Run multi-resolution Leiden clustering, silhouette evaluation, and UMAP plotting."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    from sklearn.metrics import silhouette_score

    configure_matplotlib()
    res_list = parse_float_list(resolutions, [0.4, 0.8])
    if primary_resolution is not None:
        if primary_resolution <= 0:
            raise ValueError(f"primary_resolution must be > 0, got {primary_resolution}.")
        if not any(np.isclose(r, primary_resolution) for r in res_list):
            res_list = [float(primary_resolution)] + res_list
    if any(r <= 0 for r in res_list):
        raise ValueError(f"All clustering resolutions must be > 0, got {res_list}.")
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    rep = use_rep or ("X_pca_integrated" if "X_pca_integrated" in adata.obsm else "X_pca")
    if rep not in adata.obsm:
        raise ValueError(f"Embedding '{rep}' not found in adata.obsm; run sc_dimred first.")

    with redirect_to_stderr():
        if recompute_neighbors or "neighbors" not in adata.uns:
            k_nn = max(2, min(n_neighbors, adata.n_obs - 1))
            sc.pp.neighbors(adata, n_neighbors=k_nn, use_rep=rep, random_state=seed)
        if recompute_neighbors or "X_umap" not in adata.obsm:
            sc.tl.umap(adata, random_state=seed)

        emb = np.asarray(adata.obsm[rep], dtype=np.float64)
        res_summary = []
        res_keys = []
        for r in res_list:
            key = f"leiden_{str(r).replace('.', '_')}"
            info(f"Clustering Leiden resolution={r} -> obs['{key}']")
            _run_leiden_compat(adata, resolution=r, key_added=key, seed=seed)
            labels = adata.obs[key].astype(str).to_numpy()
            n_clusters = int(len(np.unique(labels)))
            sil = None
            if 2 <= n_clusters < adata.n_obs:
                # Subsample for speed on very large atlases (>10k cells)
                if adata.n_obs > 10000:
                    rng = np.random.default_rng(seed)
                    idx = rng.choice(adata.n_obs, size=10000, replace=False)
                    sil = round(float(silhouette_score(emb[idx], labels[idx])), 4)
                else:
                    sil = round(float(silhouette_score(emb, labels)), 4)
            counts = {str(k): int(v) for k, v in adata.obs[key].value_counts().sort_index().items()}
            res_summary.append(
                {
                    "resolution": float(r),
                    "key": key,
                    "n_clusters": n_clusters,
                    "silhouette_score": sil,
                    "cluster_sizes": counts,
                }
            )
            res_keys.append(key)

        # Set primary 'leiden' column
        prim_r = next((r for r in res_list if primary_resolution is not None and np.isclose(r, primary_resolution)), res_list[0])
        prim_key = f"leiden_{str(prim_r).replace('.', '_')}"
        adata.obs["leiden"] = adata.obs[prim_key].copy()

        if adata.obs["leiden"].nunique() >= 2:
            try:
                sc.tl.dendrogram(adata, groupby="leiden", use_rep=rep)
            except Exception:  # noqa: BLE001
                pass

    figures: list[str] = []
    tables: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        with redirect_to_stderr():
            sc.pl.umap(adata, color=res_keys, legend_loc="on data", ncols=min(3, len(res_keys)), show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "umap_clusters.png"))

        # Primary cluster sizes barplot
        vc = adata.obs["leiden"].value_counts().sort_index()
        fig, ax = plt.subplots(figsize=(max(6, 0.5 * len(vc)), 4))
        ax.bar(vc.index.astype(str), vc.values, color="#3182CE")
        ax.set_xlabel(f"Cluster (leiden, res={prim_r})")
        ax.set_ylabel("Cells")
        ax.set_title(f"Cluster Cell Counts (n={len(vc)} clusters)")
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "cluster_sizes.png"))

        rows = []
        for entry in res_summary:
            for cl, cnt in entry["cluster_sizes"].items():
                rows.append(
                    {
                        "resolution": entry["resolution"],
                        "key": entry["key"],
                        "cluster": cl,
                        "n_cells": cnt,
                        "pct_cells": round(100.0 * cnt / max(1, adata.n_obs), 3),
                        "silhouette_score": entry["silhouette_score"],
                    }
                )
        tbl_path = out_dir / "cluster_summary.tsv"
        pd.DataFrame(rows).to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")
        tables.append(str(tbl_path))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "use_rep": rep,
        "primary_key": "leiden",
        "primary_resolution": float(prim_r),
        "n_clusters_primary": int(adata.obs["leiden"].nunique()),
        "resolutions": res_summary,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_cluster", input_path=input_path)


if __name__ == "__main__":
    main()
