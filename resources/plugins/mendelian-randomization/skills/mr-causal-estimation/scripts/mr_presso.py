#!/usr/bin/env python3
"""
MR-PRESSO: Mendelian Randomization Pleiotropy RESidual Sum and Outlier Test.

Implements Verbanck et al. (Nature Genetics 2018; rondolab/MR-PRESSO):
  1. Computes observed Leave-One-Out IVW residual sum of squares (RSS_obs)
     and per-SNP RSS contributions across J >= 4 harmonized instruments.
  2. Runs vectorized parametric Monte Carlo null simulation (NbDistribution
     draws, default 2000) to compute:
       - Global horizontal pleiotropy test p-value (P_global).
       - Per-SNP Outlier test p-values (raw & Bonferroni-adjusted).
  3. Re-estimates causal effect after removing significant outliers (Raw vs
     Outlier-Corrected multiplicative random-effects IVW) and runs the
     Verbanck et al. Distortion test comparing raw vs outlier-corrected slopes.
  4. Emits mr_presso_summary.tsv, mr_presso_outliers.tsv, and
     mr_presso_diagnostics.png.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def fit_ivw_mre(bx: np.ndarray, by: np.ndarray, sey: np.ndarray) -> Tuple[float, float, float, float, float]:
    """Multiplicative random-effects IVW (no intercept)."""
    w = 1.0 / (sey ** 2)
    denom = float(np.sum(w * (bx ** 2)))
    if denom <= 1e-18:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    beta = float(np.sum(w * bx * by) / denom)
    resid = by - beta * bx
    q_stat = float(np.sum(w * (resid ** 2)))
    df = max(len(bx) - 1, 1)
    q_p = float(chi2.sf(q_stat, df=df))
    phi = max(1.0, q_stat / df)
    se = math.sqrt(max(phi / denom, 1e-18))
    pval = float(2.0 * norm.sf(abs(beta / se)))
    return beta, se, pval, q_stat, q_p


def loo_ivw_rss_vectorized(bx: np.ndarray, by: np.ndarray, w: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Vectorized Leave-One-Out IVW slope and per-SNP weighted squared residual.
    Supports 1D arrays (J,) or 2D simulation arrays (B, J).
    Returns (beta_loo, e_j, rss_total).
    """
    s_xy = np.sum(w * bx * by, axis=-1, keepdims=True) - w * bx * by
    s_xx = np.sum(w * (bx ** 2), axis=-1, keepdims=True) - w * (bx ** 2)
    beta_loo = s_xy / np.maximum(s_xx, 1e-18)
    e_j = w * ((by - beta_loo * bx) ** 2)
    rss = np.sum(e_j, axis=-1)
    return beta_loo, e_j, rss


def make_figure(
    df: pd.DataFrame,
    raw_beta: float,
    corr_beta: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    ax0 = axes[0]
    norm_df = df[~df["is_outlier"]]
    out_df = df[df["is_outlier"]]
    ax0.errorbar(
        norm_df["beta_exp"], norm_df["beta_out"],
        xerr=norm_df["se_exp"], yerr=norm_df["se_out"],
        fmt="o", color="#2563EB", ecolor="#93C5FD", alpha=0.85, markersize=5, label=f"Retained SNPs (n={len(norm_df)})",
    )
    if len(out_df) > 0:
        ax0.errorbar(
            out_df["beta_exp"], out_df["beta_out"],
            xerr=out_df["se_exp"], yerr=out_df["se_out"],
            fmt="D", color="#DC2626", ecolor="#FCA5A5", markersize=6.5, zorder=5, label=f"MR-PRESSO Outliers (n={len(out_df)})",
        )
        for _, r in out_df.iterrows():
            ax0.annotate(str(r["SNP"]), (r["beta_exp"], r["beta_out"]), xytext=(4, 4), textcoords="offset points", fontsize=7.8, color="#991B1B")

    x_grid = np.linspace(min(0.0, float(df["beta_exp"].min()) * 1.05), max(0.0, float(df["beta_exp"].max()) * 1.05), 100)
    if np.isfinite(raw_beta):
        ax0.plot(x_grid, raw_beta * x_grid, color="#64748B", linestyle="--", linewidth=1.7, label=f"Raw IVW (β={raw_beta:.3f})")
    if np.isfinite(corr_beta) and len(out_df) > 0:
        ax0.plot(x_grid, corr_beta * x_grid, color="#16A34A", linewidth=2.0, label=f"Outlier-corrected IVW (β={corr_beta:.3f})")
    ax0.axhline(0, color="#CBD5E1", linewidth=0.8)
    ax0.axvline(0, color="#CBD5E1", linewidth=0.8)
    ax0.set_xlabel("SNP Effect on Exposure (Beta)")
    ax0.set_ylabel("SNP Effect on Outcome (Beta)")
    ax0.set_title("A. MR-PRESSO Raw vs Outlier-Corrected IVW", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8.0, loc="best")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    ax1 = axes[1]
    top_df = df.sort_values("rss_obs_snp", ascending=False).head(min(20, len(df))).iloc[::-1]
    colors = ["#DC2626" if o else "#3B82F6" for o in top_df["is_outlier"]]
    ax1.barh(np.arange(len(top_df)), top_df["rss_obs_snp"].values, color=colors, alpha=0.84, edgecolor="#1E293B", linewidth=0.5)
    ax1.set_yticks(np.arange(len(top_df)))
    ax1.set_yticklabels(top_df["SNP"].tolist(), fontsize=7.8)
    ax1.set_xlabel("Per-SNP LOO Weighted Residual Sum of Squares (RSS_j)")
    ax1.set_title("B. Top Per-SNP Pleiotropy RSS Contributions", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="MR-PRESSO Global, Outlier, and Distortion Pleiotropy Tests (Verbanck et al. 2018)."
    )
    parser.add_argument("--harmonized", required=True, help="Harmonized exposure-outcome TSV/CSV with SNP, beta_exp, se_exp, beta_out, se_out.")
    parser.add_argument("--output_dir", required=True, help="Output directory for MR-PRESSO summary, outlier table, and diagnostic plot.")
    parser.add_argument("--n_sim", type=int, default=2000, help="Number of parametric Monte Carlo null simulations (default: 2000).")
    parser.add_argument("--alpha", type=float, default=0.05, help="Significance threshold for global and Bonferroni outlier tests (default: 0.05).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility (default: 42).")
    args = parser.parse_args()

    in_path = Path(args.harmonized)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)

    snp_c = pick_col(df, ["SNP", "rsid", "variant_id", "id"])
    bx_c = pick_col(df, ["beta_exp", "beta.exposure", "b_exp", "exposure_beta"])
    sex_c = pick_col(df, ["se_exp", "se.exposure", "exposure_se"])
    by_c = pick_col(df, ["beta_out", "beta.outcome", "b_out", "outcome_beta"])
    sey_c = pick_col(df, ["se_out", "se.outcome", "outcome_se"])

    if not all([bx_c, sex_c, by_c, sey_c]):
        print("ERROR: Input must contain beta_exp, se_exp, beta_out, se_out (or TwoSampleMR equivalents).", file=sys.stderr)
        sys.exit(1)

    work = pd.DataFrame({
        "SNP": df[snp_c].astype(str).str.strip() if snp_c else [f"SNP_{i+1}" for i in range(len(df))],
        "beta_exp": pd.to_numeric(df[bx_c], errors="coerce"),
        "se_exp": pd.to_numeric(df[sex_c], errors="coerce"),
        "beta_out": pd.to_numeric(df[by_c], errors="coerce"),
        "se_out": pd.to_numeric(df[sey_c], errors="coerce"),
    }).dropna()

    valid = (work["se_exp"] > 0) & (work["se_out"] > 0) & np.isfinite(work["beta_exp"]) & np.isfinite(work["beta_out"])
    n_drop = int((~valid).sum())
    if n_drop > 0:
        print(f"WARNING: Dropped {n_drop} SNP row(s) with non-positive SE or non-finite beta.", file=sys.stderr)
        work = work[valid].reset_index(drop=True)

    J = len(work)
    if J < 4:
        print(f"ERROR: MR-PRESSO requires at least 4 valid harmonized SNPs (got {J}).", file=sys.stderr)
        sys.exit(1)

    bx = work["beta_exp"].values.astype(float)
    sex = work["se_exp"].values.astype(float)
    by = work["beta_out"].values.astype(float)
    sey = work["se_out"].values.astype(float)
    w = 1.0 / (sey ** 2)

    # Validate non-degenerate exposure instrument variance (both overall and LOO)
    total_sxx = float(np.sum(w * (bx ** 2)))
    loo_sxx = total_sxx - w * (bx ** 2)
    if total_sxx <= 1e-12 or np.any(loo_sxx <= 1e-12):
        print("ERROR: Degenerate exposure instrument effects (zero or single non-zero beta_exp); cannot compute LOO IVW.", file=sys.stderr)
        sys.exit(1)

    # Orient exposure effects positive for clean visualization (invariant for IVW/RSS)
    sign = np.where(bx < 0, -1.0, 1.0)
    bx = bx * sign
    by = by * sign
    work["beta_exp"] = bx
    work["beta_out"] = by

    # Step 1: Observed LOO RSS
    beta_loo_obs, e_obs, rss_obs = loo_ivw_rss_vectorized(bx, by, w)
    rss_obs = float(rss_obs)

    # Step 2: Parametric Monte Carlo simulation under no-pleiotropy null (coupled to simulated bx_sim)
    B = max(int(args.n_sim), 200)
    rng = np.random.default_rng(args.seed)
    bx_sim = rng.normal(loc=bx[None, :], scale=sex[None, :], size=(B, J))
    by_sim = rng.normal(loc=beta_loo_obs[None, :] * bx_sim, scale=sey[None, :], size=(B, J))
    _, e_sim, rss_sim = loo_ivw_rss_vectorized(bx_sim, by_sim, w[None, :])

    p_global = float((1 + np.sum(rss_sim >= rss_obs)) / (B + 1))
    p_out_raw = (1.0 + np.sum(e_sim >= e_obs[None, :], axis=0)) / (B + 1.0)
    p_out_bonf = np.minimum(1.0, J * p_out_raw)
    is_outlier = (p_global < args.alpha) & (p_out_bonf < args.alpha)

    work["loo_ivw_beta"] = np.round(beta_loo_obs, 5)
    work["rss_obs_snp"] = np.round(e_obs, 4)
    work["outlier_pval_raw"] = p_out_raw
    work["outlier_pval_bonf"] = p_out_bonf
    work["is_outlier"] = is_outlier
    work.to_csv(out_dir / "mr_presso_outliers.tsv", sep="\t", index=False)

    # Step 3: Raw vs Outlier-Corrected IVW & Distortion test
    b_raw, se_raw, p_raw, q_raw, qp_raw = fit_ivw_mre(bx, by, sey)
    n_out = int(np.sum(is_outlier))

    b_corr = se_corr = p_corr = dist_coef = dist_p = np.nan
    if n_out > 0 and (J - n_out) < 2:
        print(f"WARNING: {n_out}/{J} SNPs flagged as outliers; fewer than 2 SNPs remain so Outlier-Corrected IVW cannot be fit.", file=sys.stderr)
    elif n_out > 0 and (J - n_out) >= 2:
        keep = ~is_outlier
        b_corr, se_corr, p_corr, _, _ = fit_ivw_mre(bx[keep], by[keep], sey[keep])
        if np.isfinite(b_corr) and abs(b_corr) >= 1e-6:
            dist_coef = 100.0 * (b_raw - b_corr) / abs(b_corr)
        else:
            dist_coef = np.nan

        # Distortion test: empirical distribution of |b_raw - b_sub| dropping n_out random SNPs
        obs_diff = abs(b_raw - b_corr)
        diffs = np.empty(B, dtype=float)
        for b_idx in range(B):
            drop_idx = rng.choice(J, size=n_out, replace=False)
            mask = np.ones(J, dtype=bool)
            mask[drop_idx] = False
            b_sub, _, _, _, _ = fit_ivw_mre(bx[mask], by[mask], sey[mask])
            diffs[b_idx] = abs(b_raw - b_sub) if np.isfinite(b_sub) else np.nan
        valid_diffs = diffs[np.isfinite(diffs)]
        if len(valid_diffs) > 0:
            dist_p = float((1 + np.sum(valid_diffs >= obs_diff)) / (len(valid_diffs) + 1))

    summary_rows = [
        {
            "analysis": "Raw_IVW",
            "n_snps": J,
            "beta": round(b_raw, 5),
            "se": round(se_raw, 5),
            "pval": p_raw,
            "rss_obs": round(rss_obs, 4),
            "global_test_pval": p_global,
            "n_outliers": n_out,
            "distortion_pct": round(dist_coef, 2) if np.isfinite(dist_coef) else np.nan,
            "distortion_pval": dist_p if np.isfinite(dist_p) else np.nan,
        }
    ]
    if n_out > 0 and np.isfinite(b_corr):
        summary_rows.append({
            "analysis": "Outlier_Corrected_IVW",
            "n_snps": J - n_out,
            "beta": round(b_corr, 5),
            "se": round(se_corr, 5),
            "pval": p_corr,
            "rss_obs": np.nan,
            "global_test_pval": p_global,
            "n_outliers": n_out,
            "distortion_pct": round(dist_coef, 2) if np.isfinite(dist_coef) else np.nan,
            "distortion_pval": dist_p if np.isfinite(dist_p) else np.nan,
        })
    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(out_dir / "mr_presso_summary.tsv", sep="\t", index=False)
    make_figure(work, b_raw, b_corr, out_dir / "mr_presso_diagnostics.png")

    print(f"MR-PRESSO complete on {J} SNPs ({B} simulations): RSS_obs={rss_obs:.2f}, Global p={p_global:.4g}, Outliers={n_out}.")
    print(f"  Raw IVW: beta={b_raw:.4f} (SE={se_raw:.4f}, p={p_raw:.3e})")
    if n_out > 0 and np.isfinite(b_corr):
        dist_str = f"{dist_coef:+.1f}%" if np.isfinite(dist_coef) else "N/A (b_corr≈0)"
        print(f"  Outlier-Corrected IVW ({J - n_out} SNPs): beta={b_corr:.4f} (SE={se_corr:.4f}, p={p_corr:.3e}) | Distortion={dist_str} (p={dist_p:.4g})")


if __name__ == "__main__":
    main()
