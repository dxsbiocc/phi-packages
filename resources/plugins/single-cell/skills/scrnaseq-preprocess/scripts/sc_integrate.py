#!/usr/bin/env python3
"""sc_integrate: Multi-sample batch integration (Harmony, ComBat, or BBKNN).

Follows NBIS workshop-scRNAseq Lab 03 (scanpy_03_integration):
  1. Integrates batches using Harmony (`harmonypy.run_harmony` on PCA), ComBat
     (`sc.pp.combat` on unscaled `lognorm` + fresh PCA), or BBKNN (if installed).
  2. Preserves `X_umap_unintegrated` and computes `X_pca_integrated` + `X_umap`.
  3. Evaluates batch mixing quantitatively via normalized k-NN batch Shannon entropy
     before vs after integration.
  4. Exports side-by-side before/after UMAP comparison plot and batch summary table.
"""

from __future__ import annotations

import importlib.util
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
    redirect_to_stderr,
    save_adata,
    save_fig,
)


def _knn_batch_entropy(embedding: np.ndarray, batch_labels: np.ndarray, k: int = 15) -> float:
    """Compute mean normalized Shannon entropy (0=segregated, 1=perfectly mixed) of k-NN batches."""
    from sklearn.neighbors import NearestNeighbors

    n_cells = embedding.shape[0]
    cats, inv = np.unique(batch_labels.astype(str), return_inverse=True)
    n_batches = len(cats)
    if n_batches < 2 or n_cells <= k:
        return 0.0
    k_eff = min(k, n_cells - 1)
    nn = NearestNeighbors(n_neighbors=k_eff + 1, metric="euclidean").fit(embedding)
    idx = nn.kneighbors(embedding, return_distance=False)[:, 1:]
    entropies = np.zeros(n_cells, dtype=np.float64)
    log_b = np.log(float(n_batches))
    for i in range(n_cells):
        counts = np.bincount(inv[idx[i]], minlength=n_batches).astype(np.float64)
        probs = counts[counts > 0] / k_eff
        entropies[i] = -float(np.sum(probs * np.log(probs))) / log_b
    return round(float(np.mean(entropies)), 4)


def _run_pca_compat(adata, n_comps: int, seed: int) -> None:
    import scanpy as sc

    sig = inspect.signature(sc.tl.pca)
    kwargs: dict = {"n_comps": n_comps, "svd_solver": "arpack", "random_state": seed}
    if "highly_variable" in adata.var.columns and int(adata.var["highly_variable"].sum()) >= n_comps:
        if "mask_var" in sig.parameters:
            kwargs["mask_var"] = "highly_variable"
        elif "use_highly_variable" in sig.parameters:
            kwargs["use_highly_variable"] = True
    sc.tl.pca(adata, **kwargs)


@click.command()
@click.option("--input", "input_path", required=True, help="Input .h5ad with X_pca (from sc_dimred).")
@click.option("--output", "output_path", default=None, help="Output integrated .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for before/after UMAP plot and metrics.")
@click.option("--batch_key", required=True, help="Column in adata.obs identifying technical batches/samples.")
@click.option(
    "--method",
    type=click.Choice(["harmony", "combat", "bbknn"]),
    default="harmony",
    show_default=True,
    help="Batch integration algorithm.",
)
@click.option("--n_pcs", type=int, default=30, show_default=True, help="Number of PCs to use.")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="k-NN neighbors after integration.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    batch_key: str,
    method: str,
    n_pcs: int,
    n_neighbors: int,
    seed: int,
) -> None:
    """Integrate multi-sample scRNA-seq batches using Harmony, ComBat, or BBKNN."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    if batch_key not in adata.obs.columns:
        raise ValueError(f"batch_key '{batch_key}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")
    if "X_pca" not in adata.obsm:
        raise ValueError("X_pca missing from adata.obsm; run sc_dimred before sc_integrate.")

    adata.obs[batch_key] = adata.obs[batch_key].astype(str).astype("category")
    batch_counts = [
        {"batch": str(k), "cells": int(v)} for k, v in adata.obs[batch_key].value_counts().items()
    ]
    if len(batch_counts) < 2:
        raise ValueError(f"batch_key '{batch_key}' has only {len(batch_counts)} unique batch; >=2 required.")

    # Preserve unintegrated UMAP for before/after comparison
    if "X_umap" in adata.obsm and "X_umap_unintegrated" not in adata.obsm:
        adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"].copy()

    x_pca = np.asarray(adata.obsm["X_pca"], dtype=np.float64)
    use_pcs = min(n_pcs, x_pca.shape[1])
    k_nn = max(2, min(n_neighbors, adata.n_obs - 1))
    batch_arr = adata.obs[batch_key].to_numpy()
    entropy_before = _knn_batch_entropy(x_pca[:, :use_pcs], batch_arr, k=k_nn)

    notes: list[str] = []
    with redirect_to_stderr():
        if method == "harmony":
            import harmonypy as hm

            info(f"Running Harmony integration on '{batch_key}' ({use_pcs} PCs)")
            ho = hm.run_harmony(x_pca[:, :use_pcs], adata.obs, batch_key, random_state=seed)
            z_corr = np.asarray(ho.Z_corr)
            if z_corr.shape[0] != adata.n_obs and z_corr.shape[1] == adata.n_obs:
                z_corr = z_corr.T
            adata.obsm["X_pca_harmony"] = z_corr.astype(np.float32)
            adata.obsm["X_pca_integrated"] = adata.obsm["X_pca_harmony"].copy()
            sc.pp.neighbors(adata, n_neighbors=k_nn, n_pcs=use_pcs, use_rep="X_pca_integrated", random_state=seed)
            sc.tl.umap(adata, random_state=seed)

        elif method == "combat":
            info(f"Running ComBat integration on '{batch_key}' using lognorm layer")
            src = adata.copy()
            if "lognorm" in adata.layers:
                src.X = adata.layers["lognorm"].copy()
            # Filter all-zero genes before ComBat to avoid divide-by-zero NaNs
            arr = src.X.toarray() if hasattr(src.X, "toarray") else np.asarray(src.X, dtype=np.float64)
            keep_g = np.nanvar(arr, axis=0) > 1e-12
            if int(keep_g.sum()) < max(3, use_pcs):
                raise ValueError("Too few variable genes available for ComBat integration.")
            src = src[:, keep_g].copy()
            sc.pp.combat(src, key=batch_key)
            src.X = np.nan_to_num(np.asarray(src.X, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
            sc.pp.scale(src, max_value=10)
            _run_pca_compat(src, n_comps=min(use_pcs, src.n_obs - 1, src.n_vars - 1), seed=seed)
            adata.obsm["X_pca_integrated"] = np.asarray(src.obsm["X_pca"], dtype=np.float32)
            sc.pp.neighbors(adata, n_neighbors=k_nn, n_pcs=adata.obsm["X_pca_integrated"].shape[1], use_rep="X_pca_integrated", random_state=seed)
            sc.tl.umap(adata, random_state=seed)
            notes.append("ComBat ran on unscaled lognorm expression (zero-variance genes filtered); fresh PCA computed.")

        elif method == "bbknn":
            if importlib.util.find_spec("bbknn") is None:
                raise RuntimeError("bbknn is not installed; use --method harmony or --method combat.")
            info(f"Running BBKNN integration on '{batch_key}'")
            bbknn_fn = getattr(sc.pp, "bbknn", None) or sc.external.pp.bbknn
            bbknn_fn(adata, batch_key=batch_key, n_pcs=use_pcs)
            adata.obsm["X_pca_integrated"] = adata.obsm["X_pca"][:, :use_pcs].copy()
            sc.tl.umap(adata, random_state=seed)
            notes.append("BBKNN modifies the neighbor graph directly without altering PCA coordinates.")

    adata.obsm["X_umap_integrated"] = adata.obsm["X_umap"].copy()
    entropy_after = _knn_batch_entropy(
        np.asarray(adata.obsm["X_pca_integrated"], dtype=np.float64)[:, :use_pcs],
        batch_arr,
        k=k_nn,
    )

    figures: list[str] = []
    tables: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
        cats = adata.obs[batch_key].cat.categories.tolist()
        cmap = plt.get_cmap("tab20" if len(cats) > 10 else "tab10")
        codes = adata.obs[batch_key].cat.codes.to_numpy()

        before_xy = adata.obsm.get("X_umap_unintegrated", adata.obsm["X_pca"][:, :2])
        after_xy = adata.obsm["X_umap_integrated"]
        for ax, xy, title in (
            (axes[0], before_xy, f"Before ({batch_key}, H={entropy_before:.3f})"),
            (axes[1], after_xy, f"After {method} (H={entropy_after:.3f})"),
        ):
            for idx_c, cat in enumerate(cats):
                mask = codes == idx_c
                ax.scatter(xy[mask, 0], xy[mask, 1], s=8, alpha=0.7, color=cmap(idx_c % cmap.N), label=str(cat), edgecolors="none")
            ax.set_title(title)
            ax.set_xlabel("UMAP1")
            ax.set_ylabel("UMAP2")
        axes[1].legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=2, title=batch_key)
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / f"integration_{method}_compare.png"))

        tbl_path = out_dir / "integration_batch_summary.tsv"
        pd.DataFrame(batch_counts).to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")
        tables.append(str(tbl_path))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "method": method,
        "batch_key": batch_key,
        "n_batches": len(batch_counts),
        "batches": batch_counts,
        "integrated_rep": "X_pca_integrated",
        "knn_batch_entropy_before": entropy_before,
        "knn_batch_entropy_after": entropy_after,
        "notes": notes,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_integrate", input_path=input_path)


if __name__ == "__main__":
    main()
