#!/usr/bin/env python3
"""scatac_tf_deviation: GC-matched chromVAR-style per-cell TF motif deviation Z-scores in Python."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    bh_fdr,
    configure_matplotlib,
    emit,
    handle_errors,
    info,
    load_in_memory_adata,
    save_fig,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input cell-by-peak .h5ad path.")
@click.option("--motif_matches", required=True, help="TSV/CSV of peak-to-motif binary matches (columns: peak, motif).")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad storing obsm['X_tf_deviation'].")
@click.option("--output_dir", required=True, help="Output directory for TF deviation summary and heatmap.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster or cell-type column in adata.obs.")
@click.option("--n_bg", type=int, default=50, show_default=True, help="Number of mean-accessibility-matched background peak sets.")
@click.option("--min_peaks", type=int, default=10, show_default=True, help="Minimum matched peaks required per motif.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed for background sampling.")
@handle_errors
def main(
    input_path: str,
    motif_matches: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    n_bg: int,
    min_peaks: int,
    seed: int,
) -> None:
    """Compute chromVAR-style background-matched TF motif deviation Z-scores per cell."""
    import matplotlib.pyplot as plt

    if n_bg < 1 or min_peaks < 1:
        raise ValueError("n_bg and min_peaks must be >= 1.")
    configure_matplotlib()
    info(f"Loading peak matrix {input_path}")
    adata = load_in_memory_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    mp = Path(motif_matches)
    if not mp.is_file():
        raise FileNotFoundError(f"motif_matches file not found: {mp}")
    sep = "," if mp.suffix.lower() == ".csv" else "\t"
    mdf = pd.read_csv(mp, sep=sep)
    cols = {c.strip().lower(): c for c in mdf.columns}
    pk_col = cols.get("peak") or cols.get("region")
    mf_col = cols.get("motif") or cols.get("tf")
    if not pk_col or not mf_col:
        raise ValueError("motif_matches requires 'peak' (or 'region') and 'motif' (or 'tf') columns.")

    peak_to_idx = {str(p): i for i, p in enumerate(adata.var_names)}
    mdf["idx"] = mdf[pk_col].astype(str).map(peak_to_idx)
    mdf = mdf.dropna(subset=["idx"]).copy()
    mdf["idx"] = mdf["idx"].astype(int)

    motif_sets = []
    for motif, sub in mdf.groupby(mf_col):
        idxs = np.unique(sub["idx"].to_numpy())
        if len(idxs) >= min_peaks:
            motif_sets.append((str(motif), idxs))
    if not motif_sets:
        raise ValueError(f"No motifs had >= {min_peaks} peaks matching adata.var_names.")

    X = adata.X.toarray().astype(np.float64) if hasattr(adata.X, "toarray") else np.asarray(adata.X, dtype=np.float64)
    cell_totals = np.maximum(X.sum(axis=1), 1.0)
    peak_totals = X.sum(axis=0)
    peak_frac = peak_totals / np.maximum(peak_totals.sum(), 1.0)

    # Bin peaks by log accessibility for matched background sampling
    n_bins = min(20, max(2, adata.n_vars // 20))
    if np.nanstd(peak_totals) < 1e-12:
        peak_bins = np.zeros(adata.n_vars, dtype=int)
    else:
        try:
            peak_bins = np.asarray(pd.qcut(np.log1p(peak_totals), q=n_bins, labels=False, duplicates="drop"))
        except ValueError:
            peak_bins = np.zeros(adata.n_vars, dtype=int)
    bin_to_peaks = {int(b): np.flatnonzero(peak_bins == b) for b in np.unique(peak_bins)}

    rng = np.random.default_rng(seed)
    z_mat = np.zeros((adata.n_obs, len(motif_sets)), dtype=np.float64)
    motif_names = [m[0] for m in motif_sets]

    info(f"Computing chromVAR-style deviations for {len(motif_names)} motifs (n_bg={n_bg})")
    for j, (_, idxs) in enumerate(motif_sets):
        obs_counts = X[:, idxs].sum(axis=1)
        exp_counts = cell_totals * float(peak_frac[idxs].sum())
        raw_dev = (obs_counts - exp_counts) / np.maximum(exp_counts, 1e-6)

        bg_devs = np.zeros((adata.n_obs, n_bg), dtype=np.float64)
        idx_bins = peak_bins[idxs]
        for b_iter in range(n_bg):
            bg_idx = np.array([rng.choice(bin_to_peaks[int(b)]) for b in idx_bins], dtype=int)
            bg_obs = X[:, bg_idx].sum(axis=1)
            bg_exp = cell_totals * float(peak_frac[bg_idx].sum())
            bg_devs[:, b_iter] = (bg_obs - bg_exp) / np.maximum(bg_exp, 1e-6)

        bg_mean = bg_devs.mean(axis=1)
        bg_sd = np.maximum(bg_devs.std(axis=1), 1e-6)
        z_mat[:, j] = (raw_dev - bg_mean) / bg_sd

    adata.obsm["X_tf_deviation"] = z_mat.astype(np.float32)
    adata.uns["tf_deviation_names"] = motif_names

    levels = sorted_levels(adata.obs[group_by])
    grp_arr = adata.obs[group_by].astype(str).to_numpy()
    mean_df = pd.DataFrame(index=levels, columns=motif_names, dtype=np.float64)
    rows = []
    for j, m_name in enumerate(motif_names):
        vals = z_mat[:, j]
        for g in levels:
            in_g = vals[grp_arr == g]
            out_g = vals[grp_arr != g]
            m_in = float(np.mean(in_g))
            m_out = float(np.mean(out_g)) if len(out_g) else np.nan
            mean_df.loc[g, m_name] = m_in
            _, pval = mannwhitneyu(in_g, out_g, alternative="two-sided") if (len(in_g) >= 2 and len(out_g) >= 2) else (np.nan, np.nan)
            rows.append({"group": g, "motif": m_name, "mean_z": round(m_in, 4), "delta_z": round(m_in - m_out, 4) if np.isfinite(m_out) else None, "pvalue": float(pval) if np.isfinite(pval) else None})

    res_df = pd.DataFrame(rows)
    res_df["padj"] = bh_fdr(np.array([r if r is not None else np.nan for r in res_df["pvalue"]], dtype=np.float64))
    res_df = res_df.sort_values(["group", "pvalue"], na_position="last").reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_path = out_dir / "scatac_tf_deviations.tsv"
    res_df.to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")

    top_m = mean_df.var(axis=0).sort_values(ascending=False).head(min(25, len(motif_names))).index.tolist()
    plot_df = mean_df[top_m].astype(float)
    vals = plot_df.to_numpy(dtype=np.float64)
    vmax = float(np.nanmax(np.abs(vals))) if np.isfinite(vals).any() else 1.0
    if vmax <= 0.0:
        vmax = 1.0
    fig, ax = plt.subplots(figsize=(max(6, 0.55 * len(top_m)), max(4, 0.45 * len(levels))))
    im = ax.imshow(vals, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(np.arange(len(top_m)))
    ax.set_xticklabels(top_m, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(levels)))
    ax.set_yticklabels(levels, fontsize=8)
    ax.set_title(f"Mean TF Motif Deviation Z-scores by {group_by}")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Mean Deviation Z")
    fig.tight_layout()
    fig_path = save_fig(fig, out_dir / "scatac_tf_deviation_heatmap.png")

    saved = None
    if output_path:
        op = Path(output_path)
        op.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(str(op))
        saved = str(op)

    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "n_motifs_scored": len(motif_names),
        "n_bg": n_bg,
        "top_deviations": res_df.sort_values("delta_z", ascending=False).head(15).to_dict(orient="records"),
        "figures": [fig_path],
        "tables": [str(tbl_path)],
    }
    emit(result, tool="scatac_tf_deviation", input_path=input_path)


if __name__ == "__main__":
    main()
