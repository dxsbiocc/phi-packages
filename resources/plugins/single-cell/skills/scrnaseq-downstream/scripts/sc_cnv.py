#!/usr/bin/env python3
"""sc_cnv.py — Single-cell chromosomal CNV inference & malignant cell classification.

Implements the inferCNV / Tirosh-style sliding-window expression CNV workflow:
  1. Map expressed genes onto ordered genomic coordinates (--gene_order).
  2. Center gene expression against reference normal diploid cells (--ref_groups) and winsorize outliers.
  3. Apply per-chromosome sliding-window smoothing (never crossing chromosome boundaries) + cell median centering.
  4. Compute per-cell CNV aberration score (mean squared CNV) and correlation with top-5% CNV profile.
  5. Classify malignant vs diploid cells against empirical reference-cell thresholds + plot CNV heatmap & scatter.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.ndimage import uniform_filter1d

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    infer_value_semantics,
    load_adata,
    parse_list_opt,
    save_adata,
    save_fig,
)

TOOL_NAME = "sc_cnv.py"


def _chrom_sort_key(ch: str) -> tuple[int, str]:
    c = str(ch).strip()
    c_no = re.sub(r"^chr", "", c, flags=re.IGNORECASE)
    if c_no.isdigit():
        return (int(c_no), c)
    order_map = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (order_map.get(c_no.upper(), 100), c)


def _read_gene_order(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Gene order file not found: {p}")
    raw_lines = p.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    data_lines = [ln for ln in raw_lines if ln.strip() and not ln.lstrip().startswith("#")]
    if not data_lines:
        raise ValueError(f"Gene order file is empty: {p}")
    first_line = data_lines[0]
    sep = "\t" if "\t" in first_line else ","
    # Detect whether header is present
    tokens = [t.strip().lower() for t in first_line.split(sep)]
    has_header = any(t in {"gene", "gene_id", "symbol", "chrom", "chromosome", "chr", "start"} for t in tokens)
    if has_header:
        df = pd.read_csv(p, sep=sep, comment="#", encoding="utf-8-sig")
        if df.shape[1] < 3:
            raise ValueError("--gene_order file must have >= 3 columns: gene, chrom, start.")
        cols_low = {c.lower().strip(): c for c in df.columns}
        g_col = next((cols_low[k] for k in ("gene", "gene_id", "symbol", "gene_name") if k in cols_low), df.columns[0])
        c_col = next((cols_low[k] for k in ("chrom", "chromosome", "chr", "seqnames") if k in cols_low), df.columns[1])
        s_col = next((cols_low[k] for k in ("start", "pos", "start_pos", "txstart") if k in cols_low), df.columns[2])
        out = pd.DataFrame(
            {
                "gene": df[g_col].astype(str).str.strip(),
                "chrom": df[c_col].astype(str).str.strip(),
                "start": pd.to_numeric(df[s_col], errors="coerce"),
            }
        )
    else:
        df = pd.read_csv(p, sep=sep, header=None, comment="#", encoding="utf-8-sig")
        if df.shape[1] < 3:
            raise ValueError("Headerless --gene_order file must have >= 3 columns: gene, chrom, start.")
        out = pd.DataFrame(
            {
                "gene": df.iloc[:, 0].astype(str).str.strip(),
                "chrom": df.iloc[:, 1].astype(str).str.strip(),
                "start": pd.to_numeric(df.iloc[:, 2], errors="coerce"),
            }
        )
    out = out.dropna(subset=["gene", "chrom", "start"])
    out = out[out["gene"].ne("") & out["chrom"].ne("")]
    out = out.drop_duplicates(subset=["gene"], keep="first")
    return out


def _pearson_rows_to_vec(mat: np.ndarray, ref_vec: np.ndarray) -> np.ndarray:
    """Vectorized Pearson correlation between every row of mat and 1D ref_vec."""
    r = ref_vec - np.mean(ref_vec)
    r_norm = float(np.linalg.norm(r))
    if r_norm < 1e-12:
        return np.zeros(mat.shape[0], dtype=np.float64)
    M = mat - np.mean(mat, axis=1, keepdims=True)
    m_norms = np.linalg.norm(M, axis=1)
    dots = M @ r
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = np.where(m_norms > 1e-12, dots / (m_norms * r_norm), 0.0)
    return np.clip(corr, -1.0, 1.0)


@click.command()
@click.option("--input", "input_path", required=True, type=click.Path(exists=True), help="Input .h5ad file.")
@click.option("--gene_order", required=True, type=click.Path(exists=True), help="TSV/CSV mapping gene, chrom, start.")
@click.option("--output", "output_path", default=None, type=str, help="Optional output .h5ad storing X_cnv and cnv_status.")
@click.option("--output_dir", required=True, type=str, help="Output directory for CNV tables and heatmap.")
@click.option("--group_by", default="cell_type", show_default=True, type=str, help="Cell type or cluster column in obs.")
@click.option("--ref_groups", required=True, multiple=True, help="Reference normal diploid group(s) (comma-separated or repeated).")
@click.option("--window_size", default=101, show_default=True, type=int, help="Sliding-window gene count per chromosome.")
@click.option("--clip", "clip_val", default=3.0, show_default=True, type=float, help="Winsorization cap on centered expression.")
@click.option("--noise_sd", default=0.15, show_default=True, type=float, help="Denoising deadzone threshold for heatmap display.")
@click.option("--min_genes_per_chr", default=10, show_default=True, type=int, help="Minimum matched genes required per chromosome.")
@click.option("--score_quantile", default=0.95, show_default=True, type=float, help="Reference quantile cutoff for malignant classification.")
@handle_errors
def main(
    input_path: str,
    gene_order: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    ref_groups: tuple[str, ...],
    window_size: int,
    clip_val: float,
    noise_sd: float,
    min_genes_per_chr: int,
    score_quantile: float,
) -> None:
    if window_size < 5:
        raise ValueError("--window_size must be >= 5.")
    if clip_val <= 0:
        raise ValueError("--clip must be > 0.")
    if noise_sd < 0:
        raise ValueError("--noise_sd must be >= 0.")
    if min_genes_per_chr < 1:
        raise ValueError("--min_genes_per_chr must be >= 1.")
    if not (0.5 <= score_quantile < 1.0):
        raise ValueError("--score_quantile must be in [0.5, 1.0).")

    ref_list = parse_list_opt(ref_groups)
    if not ref_list:
        raise ValueError("Provide at least one reference normal group via --ref_groups.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = load_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not found in adata.obs.")

    grp_series = adata.obs[group_by].astype(str).str.strip()
    warnings_list: list[str] = []
    present_groups = set(grp_series)
    missing_refs = [g for g in ref_list if g not in present_groups]
    if missing_refs:
        warnings_list.append(f"Requested --ref_groups not found in '{group_by}': {', '.join(missing_refs)}.")
    ref_mask = grp_series.isin(ref_list).to_numpy()
    n_ref = int(ref_mask.sum())
    if n_ref < 5:
        raise ValueError(f"Reference groups {ref_list} matched only {n_ref} cells (need >= 5).")
    if n_ref == adata.n_obs:
        raise ValueError("All cells belong to --ref_groups; no observation cells left to evaluate.")

    # Align expressed genes with genomic order
    gorder = _read_gene_order(gene_order)
    var_index = pd.Index(adata.var_names.astype(str))
    gorder = gorder[gorder["gene"].isin(var_index)].copy()
    if gorder.empty:
        raise ValueError("Zero genes overlapped between adata.var_names and --gene_order.")

    # Filter chromosomes with too few genes and sort naturally
    chr_counts = gorder["chrom"].value_counts()
    valid_chrs = sorted(
        [c for c, cnt in chr_counts.items() if cnt >= min_genes_per_chr],
        key=_chrom_sort_key,
    )
    if not valid_chrs:
        raise ValueError(
            f"No chromosomes had >= {min_genes_per_chr} matched genes (max matched per chr: {int(chr_counts.max())})."
        )
    gorder = gorder[gorder["chrom"].isin(valid_chrs)].copy()
    chr_rank = {c: i for i, c in enumerate(valid_chrs)}
    gorder["_chr_rank"] = gorder["chrom"].map(chr_rank)
    gorder = gorder.sort_values(["_chr_rank", "start", "gene"]).reset_index(drop=True)

    gene_idx = var_index.get_indexer(gorder["gene"])
    expr_mat, expr_src = get_expression_matrix(adata)
    sem = infer_value_semantics(expr_mat)
    sub_mat = expr_mat[:, gene_idx]
    X = sub_mat.toarray().astype(np.float64) if sp.issparse(sub_mat) else np.asarray(sub_mat, dtype=np.float64)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    if sem in {"raw_counts", "linear_normalized"}:
        # Compute full-transcriptome library size before CP10K + log1p normalization
        lib = np.asarray(expr_mat.sum(axis=1)).ravel().astype(np.float64)
        lib = np.where(np.isfinite(lib) & (lib > 0.0), lib, 1.0)
        X = np.log1p(np.maximum(X, 0.0) / lib[:, None] * 1e4)
        warnings_list.append(
            f"Detected {sem} in {expr_src}; applied CP10K + log1p normalization before CNV smoothing."
        )

    # Step 1: Center against reference diploid baseline and winsorize extreme single-gene outliers
    ref_mean = np.mean(X[ref_mask, :], axis=0, keepdims=True)
    X_centered = np.clip(X - ref_mean, -clip_val, clip_val)

    # Step 2: Per-chromosome sliding-window smoothing (strictly within each chromosome)
    X_cnv = np.empty_like(X_centered, dtype=np.float64)
    chr_spans: list[tuple[str, int, int]] = []
    pos = 0
    for ch in valid_chrs:
        n_g = int((gorder["chrom"] == ch).sum())
        w_eff = min(window_size, n_g)
        if w_eff % 2 == 0 and w_eff > 1:
            w_eff -= 1
        seg = X_centered[:, pos : pos + n_g]
        X_cnv[:, pos : pos + n_g] = uniform_filter1d(seg, size=w_eff, axis=1, mode="nearest")
        chr_spans.append((ch, pos, pos + n_g))
        pos += n_g

    # Step 3: Re-center each cell by its genomic median and re-zero reference baseline
    X_cnv -= np.median(X_cnv, axis=1, keepdims=True)
    X_cnv -= np.mean(X_cnv[ref_mask, :], axis=0, keepdims=True)

    # Step 4: CNV aberration score (mean squared CNV) and leave-one-out correlation with top-5% profile
    cnv_score = np.mean(X_cnv ** 2, axis=1)
    obs_idx = np.where(~ref_mask)[0]
    top_k = min(len(obs_idx), max(5, int(np.ceil(0.05 * len(obs_idx)))))
    top_obs_idx = obs_idx[np.argsort(cnv_score[obs_idx])[::-1][:top_k]]
    top_sum = np.sum(X_cnv[top_obs_idx, :], axis=0)
    top_profile = top_sum / float(top_k)
    cnv_corr = _pearson_rows_to_vec(X_cnv, top_profile)
    # Leave-one-out correction for cells inside top_obs_idx to eliminate self-correlation bias on diploid tissue
    if top_k > 1:
        for ti in top_obs_idx:
            loo_prof = (top_sum - X_cnv[ti, :]) / float(top_k - 1)
            cnv_corr[ti] = _pearson_rows_to_vec(X_cnv[ti : ti + 1, :], loo_prof)[0]

    score_thresh = float(np.quantile(cnv_score[ref_mask], score_quantile))
    corr_thresh = max(0.25, float(np.quantile(cnv_corr[ref_mask], score_quantile)))

    cnv_status = np.full(adata.n_obs, "Diploid", dtype=object)
    cnv_status[ref_mask] = "Reference"
    mal_mask = (~ref_mask) & (cnv_score > score_thresh) & (cnv_corr > corr_thresh)
    cnv_status[mal_mask] = "Malignant"

    # Save cell-level CNV scores
    cells_df = pd.DataFrame(
        {
            "cell_id": adata.obs_names.astype(str),
            group_by: grp_series.to_numpy(),
            "is_reference": ref_mask,
            "cnv_score": np.round(cnv_score, 6),
            "cnv_corr": np.round(cnv_corr, 6),
            "cnv_status": cnv_status,
        }
    )
    cells_tsv = out_dir / "cnv_cell_scores.tsv"
    cells_df.to_csv(cells_tsv, sep="\t", index=False, encoding="utf-8")

    # Group-level summary
    grp_rows: list[dict[str, Any]] = []
    for g in sorted(set(grp_series)):
        m = (grp_series == g).to_numpy()
        n_m = int(np.sum(cnv_status[m] == "Malignant"))
        grp_rows.append(
            {
                group_by: g,
                "is_reference": g in ref_list,
                "n_cells": int(m.sum()),
                "n_malignant": n_m,
                "malignant_fraction": round(n_m / float(m.sum()), 4),
                "median_cnv_score": round(float(np.median(cnv_score[m])), 6),
                "median_cnv_corr": round(float(np.median(cnv_corr[m])), 4),
            }
        )
    grp_df = pd.DataFrame(grp_rows).sort_values("median_cnv_score", ascending=False).reset_index(drop=True)
    grp_tsv = out_dir / "cnv_group_summary.tsv"
    grp_df.to_csv(grp_tsv, sep="\t", index=False, encoding="utf-8")

    # Per-group x chromosome mean CNV summary
    chr_rows: list[dict[str, Any]] = []
    for g in sorted(set(grp_series)):
        m = (grp_series == g).to_numpy()
        for ch, s_i, e_i in chr_spans:
            vals = X_cnv[m, s_i:e_i]
            chr_rows.append(
                {
                    group_by: g,
                    "chrom": ch,
                    "n_genes": e_i - s_i,
                    "mean_cnv": round(float(np.mean(vals)), 5),
                    "sd_cnv": round(float(np.std(vals, ddof=1)) if vals.size > 1 else 0.0, 5),
                }
            )
    chr_df = pd.DataFrame(chr_rows)
    chr_tsv = out_dir / "cnv_chr_summary.tsv"
    chr_df.to_csv(chr_tsv, sep="\t", index=False, encoding="utf-8")

    if output_path:
        adata.obs["cnv_score"] = cnv_score
        adata.obs["cnv_corr"] = cnv_corr
        adata.obs["cnv_status"] = pd.Categorical(cnv_status)
        adata.obsm["X_cnv"] = X_cnv.astype(np.float32)
        adata.uns["cnv_genes"] = gorder["gene"].tolist()
        adata.uns["cnv_chroms"] = gorder["chrom"].tolist()
        save_adata(adata, output_path)

    # 2-panel publication-grade figure: Heatmap + Score-vs-Corr scatter
    configure_matplotlib()
    import matplotlib.pyplot as plt

    # Subsample cells for crisp heatmap if very large (>1200 cells)
    ref_idx_all = np.where(ref_mask)[0]
    obs_idx_sorted = obs_idx[np.argsort(cnv_score[obs_idx])]
    rng_plot = np.random.default_rng(42)
    if len(ref_idx_all) > 300:
        ref_plot = np.sort(rng_plot.choice(ref_idx_all, size=300, replace=False))
    else:
        ref_plot = ref_idx_all
    if len(obs_idx_sorted) > 900:
        obs_plot = obs_idx_sorted[np.linspace(0, len(obs_idx_sorted) - 1, 900, dtype=int)]
    else:
        obs_plot = obs_idx_sorted
    row_order = np.concatenate([ref_plot, obs_plot])

    H = X_cnv[row_order, :].copy()
    if noise_sd > 0:
        H[np.abs(H) < noise_sd] = 0.0
    vmax = max(0.5, float(np.quantile(np.abs(X_cnv), 0.99)))

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.4), gridspec_kw={"width_ratios": [1.85, 1.0]})

    ax0 = axes[0]
    im = ax0.imshow(H, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax, interpolation="nearest")
    ax0.axhline(len(ref_plot) - 0.5, color="black", linewidth=1.2)
    xtick_pos = []
    xtick_lbl = []
    for ch, s_i, e_i in chr_spans:
        if s_i > 0:
            ax0.axvline(s_i - 0.5, color="#334155", linewidth=0.5, linestyle="--", alpha=0.6)
        xtick_pos.append(0.5 * (s_i + e_i - 1))
        xtick_lbl.append(re.sub(r"^chr", "", ch, flags=re.IGNORECASE))
    ax0.set_xticks(xtick_pos)
    ax0.set_xticklabels(xtick_lbl, fontsize=7.5, rotation=45, ha="right")
    ax0.set_yticks([len(ref_plot) / 2.0, len(ref_plot) + len(obs_plot) / 2.0])
    ax0.set_yticklabels([f"Reference\n(n={n_ref})", f"Observed\n(n={len(obs_idx)})"], fontsize=9)
    ax0.set_xlabel("Chromosome (Ordered Genes)")
    ax0.set_title("A. Inferred Chromosomal CNV Profile")
    fig.colorbar(im, ax=ax0, fraction=0.025, pad=0.02, label="Relative CNV Signal")

    ax1 = axes[1]
    palette = {"Reference": "#64748b", "Diploid": "#1d6996", "Malignant": "#cc503e"}
    for status_lbl in ("Reference", "Diploid", "Malignant"):
        m = cnv_status == status_lbl
        if np.any(m):
            ax1.scatter(
                cnv_score[m],
                cnv_corr[m],
                s=12,
                alpha=0.65,
                color=palette[status_lbl],
                label=f"{status_lbl} (n={int(m.sum())})",
                edgecolors="none",
            )
    ax1.axvline(score_thresh, color="#334155", linestyle="--", linewidth=0.9)
    ax1.axhline(corr_thresh, color="#334155", linestyle="--", linewidth=0.9)
    ax1.set_xlabel("CNV Aberration Score (Mean Squared CNV)")
    ax1.set_ylabel("Correlation with Top-5% CNV Profile")
    ax1.set_title("B. Malignant Cell Classification")
    ax1.legend(loc="lower right", frameon=True, fontsize=8.5)

    fig.tight_layout()
    fig_png = save_fig(fig, out_dir / "sc_cnv_heatmap.png")

    n_mal = int(mal_mask.sum())
    emit(
        {
            "tool": TOOL_NAME,
            "input": str(input_path),
            "gene_order": str(gene_order),
            "output_h5ad": str(output_path) if output_path else None,
            "expression_source": expr_src,
            "group_by": group_by,
            "ref_groups": ref_list,
            "n_cells_total": int(adata.n_obs),
            "n_reference_cells": n_ref,
            "n_observed_cells": int(len(obs_idx)),
            "n_malignant_cells": n_mal,
            "malignant_fraction_observed": round(n_mal / float(len(obs_idx)), 4),
            "n_genes_matched": int(len(gorder)),
            "n_chromosomes": int(len(valid_chrs)),
            "score_threshold": round(score_thresh, 6),
            "corr_threshold": round(corr_thresh, 4),
            "group_summary": grp_df.to_dict(orient="records"),
            "warnings": warnings_list,
            "tables": {
                "cnv_cell_scores": str(cells_tsv),
                "cnv_group_summary": str(grp_tsv),
                "cnv_chr_summary": str(chr_tsv),
            },
            "figures": [fig_png],
        },
        tool=TOOL_NAME,
        input_path=input_path,
        artifacts=[cells_tsv, grp_tsv, chr_tsv, fig_png],
    )


if __name__ == "__main__":
    main()
