#!/usr/bin/env python3
"""scatac_integrate: Multi-sample scATAC batch integration (Harmony or MNN) on X_spectral."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import configure_matplotlib, emit, handle_errors, info, obs_to_pandas, open_snap, redirect_to_stderr, save_fig


def _knn_batch_entropy(embedding: np.ndarray, batch_labels: np.ndarray, k: int = 15) -> float:
    from sklearn.neighbors import NearestNeighbors

    cats, inv = np.unique(batch_labels.astype(str), return_inverse=True)
    if len(cats) < 2 or len(embedding) <= k:
        return 0.0
    k_eff = min(k, len(embedding) - 1)
    nn = NearestNeighbors(n_neighbors=k_eff + 1).fit(embedding)
    idx = nn.kneighbors(embedding, return_distance=False)[:, 1:]
    log_b = np.log(float(len(cats)))
    ent = []
    for i in range(len(embedding)):
        cnt = np.bincount(inv[idx[i]], minlength=len(cats)).astype(np.float64)
        p = cnt[cnt > 0] / k_eff
        ent.append(-float(np.sum(p * np.log(p))) / log_b)
    return round(float(np.mean(ent)), 4)


@click.command()
@click.option("--input", "input_path", required=True, help="Input SnapATAC2 .h5ad with X_spectral.")
@click.option("--output", "output_path", required=True, help="Output integrated .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for before/after integration UMAP plot.")
@click.option("--batch_key", required=True, help="obs column defining batches/samples.")
@click.option("--method", type=click.Choice(["harmony", "mnn"]), default="harmony", show_default=True, help="Batch integration method.")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="k-NN neighbors after integration.")
@click.option("--resolution", type=float, default=0.5, show_default=True, help="Leiden clustering resolution after integration.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str,
    output_dir: str | None,
    batch_key: str,
    method: str,
    n_neighbors: int,
    resolution: float,
    seed: int,
) -> None:
    """Integrate multi-sample scATAC datasets on spectral embeddings via Harmony or MNN."""
    import matplotlib.pyplot as plt
    import snapatac2 as snap

    if resolution <= 0 or n_neighbors < 2:
        raise ValueError("resolution must be > 0 and n_neighbors must be >= 2.")
    configure_matplotlib()
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    if in_p.resolve() != out_p.resolve():
        shutil.copy2(in_p, out_p)

    out_dir = Path(output_dir) if output_dir else out_p.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    with open_snap(out_p, backed="r+") as adata:
        if batch_key not in list(obs_to_pandas(adata).columns):
            raise ValueError(f"batch_key '{batch_key}' not in adata.obs.")
        if "X_spectral" not in adata.obsm:
            raise ValueError("X_spectral missing; run scatac_preprocess first.")

        obs_df = obs_to_pandas(adata)
        batches = obs_df[batch_key].astype(str).to_numpy()
        uniq_b = sorted(set(batches))
        if len(uniq_b) < 2:
            raise ValueError(f"batch_key '{batch_key}' has fewer than 2 unique batches.")

        x_before = np.asarray(adata.obsm["X_spectral"], dtype=np.float64)
        umap_before = np.asarray(adata.obsm["X_umap"], dtype=np.float64) if "X_umap" in adata.obsm else x_before[:, :2]
        h_before = _knn_batch_entropy(x_before, batches, k=n_neighbors)

        with redirect_to_stderr():
            if method == "harmony":
                info(f"Running SnapATAC2 Harmony on '{batch_key}'")
                try:
                    snap.pp.harmony(adata, batch=batch_key, use_rep="X_spectral", key_added="X_spectral_integrated")
                except RuntimeError as exc:
                    if "dimension cannot be changed" not in str(exc):
                        raise
                    import harmonypy as hm
                    ho = hm.run_harmony(x_before, obs_df, batch_key, random_state=seed)
                    z_corr = np.asarray(ho.Z_corr, dtype=np.float64)
                    if z_corr.shape[0] != adata.n_obs and z_corr.shape[1] == adata.n_obs:
                        z_corr = z_corr.T
                    adata.obsm["X_spectral_integrated"] = z_corr
            else:
                info(f"Running SnapATAC2 MNN on '{batch_key}'")
                snap.pp.mnn_correct(adata, batch=batch_key, use_rep="X_spectral", key_added="X_spectral_integrated")

            snap.pp.knn(adata, use_rep="X_spectral_integrated", n_neighbors=min(n_neighbors, adata.n_obs - 1), random_state=seed)
            snap.tl.umap(adata, use_rep="X_spectral_integrated", random_state=seed)
            snap.tl.leiden(adata, resolution=resolution, key_added="leiden", random_state=seed)

        x_after = np.asarray(adata.obsm["X_spectral_integrated"], dtype=np.float64)
        umap_after = np.asarray(adata.obsm["X_umap"], dtype=np.float64)
        h_after = _knn_batch_entropy(x_after, batches, k=n_neighbors)
        n_clusters = int(obs_to_pandas(adata)["leiden"].nunique())

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    cmap = plt.get_cmap("tab20" if len(uniq_b) > 10 else "tab10")
    for ax, xy, title in (
        (axes[0], umap_before, f"Before ({batch_key}, H={h_before:.3f})"),
        (axes[1], umap_after, f"After {method} (H={h_after:.3f})"),
    ):
        for i, b in enumerate(uniq_b):
            m = batches == b
            ax.scatter(xy[m, 0], xy[m, 1], s=8, alpha=0.7, color=cmap(i % cmap.N), label=b, edgecolors="none")
        ax.set_title(title)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
    axes[1].legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=2, title=batch_key)
    fig.tight_layout()
    fig_path = save_fig(fig, out_dir / f"scatac_integration_{method}.png")

    result = {
        "input": input_path,
        "output": str(out_p),
        "method": method,
        "batch_key": batch_key,
        "n_batches": len(uniq_b),
        "knn_batch_entropy_before": h_before,
        "knn_batch_entropy_after": h_after,
        "n_clusters_after": n_clusters,
        "figures": [fig_path],
    }
    emit(result, tool="scatac_integrate", input_path=input_path)


if __name__ == "__main__":
    main()
