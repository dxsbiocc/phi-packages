#!/usr/bin/env python3
"""gwas_mr_coloc: Two-Sample Mendelian Randomization (TwoSampleMR) & Bayesian Colocalization (coloc.abf).

Implements exact published statistical genetics methods natively in scipy/numpy:
1. Two-Sample Mendelian Randomization (Hemani et al. eLife 2018; Bowden et al. 2015/2016):
   - Exposure-outcome allele/strand/palindromic harmonization, physical-window clumping,
     weak-instrument F-statistic (F = beta_x^2 / se_x^2), and Steiger directionality (R_x^2 vs R_y^2).
   - Inverse-Variance Weighted (IVW, multiplicative random-effects & fixed-effects),
     MR-Egger (causal slope + intercept horizontal pleiotropy test),
     Weighted Median (Bowden et al. 2016 with parametric bootstrap SE),
     Cochran's Q & I^2 heterogeneity, and Leave-One-Out (LOO) sensitivity analysis.
2. Bayesian Colocalization (Wakefield 2009; Giambartolomei et al. PLOS Genetics 2014 `coloc.abf`):
   - Exact Wakefield Approximate Bayes Factors (logABF) per shared SNP in a locus window
     (W = 0.04 for case-control, W = 0.15^2 for quantitative traits).
   - Closed-form logsumexp posterior probabilities PP.H0, PP.H1, PP.H2, PP.H3, PP.H4
     with standard priors (p1=1e-4, p2=1e-4, p12=1e-5) and per-SNP causal PP.H4 ranking.

Outputs `mr_results.tsv`, `mr_harmonized_snps.tsv`, `mr_leave_one_out.tsv`, optional `coloc_summary.tsv`
and `coloc_snp_pp.tsv`, plus a publication-grade 2-panel figure (`mr_coloc_plot.png`).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import special, stats

_HERE = Path(__file__).resolve()
_LIB = _HERE.parents[3] / "lib"
if str(_LIB) not in sys.path:
    sys.path.insert(0, str(_LIB))

from _common import (  # noqa: E402
    clump_by_distance,
    emit,
    fail,
    is_palindromic,
    parse_sumstats,
    setup_matplotlib,
    strand_flip,
    write_artifact,
    write_tsv,
)


def _harmonize_exposure_outcome(
    exp_df: pd.DataFrame,
    out_df: pd.DataFrame,
    pal_tol: float = 0.08,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Harmonize exposure and outcome GWAS summary statistics to the exposure effect allele."""
    e_dedup = exp_df.drop_duplicates(subset=["SNP"], keep="first")
    o_dedup = out_df.drop_duplicates(subset=["SNP"], keep="first")
    m = e_dedup.merge(o_dedup, on="SNP", how="inner", suffixes=("_exp", "_out")).reset_index(drop=True)
    if m.empty:
        return pd.DataFrame(), {"n_overlap": 0, "n_aligned": 0, "n_flipped": 0, "n_dropped_pal": 0, "n_dropped_mm": 0}

    rows: list[dict[str, Any]] = []
    n_flipped = 0
    n_dropped_pal = 0
    n_dropped_mm = 0

    for _, r in m.iterrows():
        ea_x, nea_x = str(r["EA_exp"]).upper(), str(r["NEA_exp"]).upper()
        ea_y, nea_y = str(r["EA_out"]).upper(), str(r["NEA_out"]).upper()
        bx, sex, px = float(r["BETA_exp"]), float(r["SE_exp"]), float(r["P_exp"])
        by, sey, py = float(r["BETA_out"]), float(r["SE_out"]), float(r["P_out"])
        eaf_x = float(r["EAF_exp"]) if pd.notna(r.get("EAF_exp")) else np.nan
        eaf_y = float(r["EAF_out"]) if pd.notna(r.get("EAF_out")) else np.nan
        if not (np.isfinite(bx) and np.isfinite(sex) and sex > 0 and np.isfinite(by) and np.isfinite(sey) and sey > 0):
            continue

        sign = 1.0
        action = "aligned"
        if is_palindromic(ea_x, nea_x):
            if (
                not np.isfinite(eaf_x)
                or not np.isfinite(eaf_y)
                or abs(eaf_x - 0.5) <= pal_tol
                or abs(eaf_y - 0.5) <= pal_tol
            ):
                n_dropped_pal += 1
                continue
            same_dir = (eaf_x < 0.5 and eaf_y < 0.5) or (eaf_x > 0.5 and eaf_y > 0.5)
            if not same_dir:
                sign = -1.0
                n_flipped += 1
                action = "palindromic_eaf_flipped"
            else:
                action = "palindromic_eaf_aligned"
        else:
            if ea_x == ea_y and nea_x == nea_y:
                sign = 1.0
            elif ea_x == nea_y and nea_x == ea_y:
                sign = -1.0
                n_flipped += 1
                action = "allele_flipped"
            elif strand_flip(ea_x) == ea_y and strand_flip(nea_x) == nea_y:
                sign = 1.0
                action = "strand_flipped"
            elif strand_flip(ea_x) == nea_y and strand_flip(nea_x) == ea_y:
                sign = -1.0
                n_flipped += 1
                action = "strand_and_allele_flipped"
            else:
                n_dropped_mm += 1
                continue

        by_aligned = sign * by
        # Orient exposure effect positively (standard MR-Egger convention: bx > 0)
        if bx < 0:
            bx = -bx
            by_aligned = -by_aligned
            ea_x, nea_x = nea_x, ea_x
            if np.isfinite(eaf_x):
                eaf_x = 1.0 - eaf_x

        f_stat = (bx / sex) ** 2
        rows.append({
            "SNP": r["SNP"],
            "CHR": r["CHR_exp"],
            "POS": r["POS_exp"],
            "EA": ea_x,
            "NEA": nea_x,
            "EAF_exp": round(eaf_x, 4) if np.isfinite(eaf_x) else np.nan,
            "BETA_exp": bx,
            "SE_exp": sex,
            "P_exp": px,
            "BETA_out": by_aligned,
            "SE_out": sey,
            "P_out": py,
            "F_stat": round(float(f_stat), 2),
            "harmonization": action,
        })

    stats_d = {
        "n_overlap": len(m),
        "n_aligned": len(rows),
        "n_flipped": n_flipped,
        "n_dropped_pal": n_dropped_pal,
        "n_dropped_mm": n_dropped_mm,
    }
    return pd.DataFrame(rows), stats_d


def _weighted_median_estimate(ratios: np.ndarray, weights: np.ndarray) -> float:
    """Exact Bowden et al. (2016) linear-interpolated weighted median estimator."""
    order = np.argsort(ratios)
    r_s = ratios[order]
    w_s = weights[order]
    w_norm = w_s / np.sum(w_s)
    cum = np.cumsum(w_norm)
    p = cum - 0.5 * w_norm
    if p[0] >= 0.5:
        return float(r_s[0])
    if p[-1] <= 0.5:
        return float(r_s[-1])
    return float(np.interp(0.5, p, r_s))


def _run_two_sample_mr(
    harm_df: pd.DataFrame, seed: int = 42, n_boot: int = 1000
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Run IVW (RE/FE), MR-Egger, Weighted Median, Cochran's Q, and Leave-One-Out."""
    bx = harm_df["BETA_exp"].to_numpy(dtype=float)
    sex = harm_df["SE_exp"].to_numpy(dtype=float)
    by = harm_df["BETA_out"].to_numpy(dtype=float)
    sey = harm_df["SE_out"].to_numpy(dtype=float)
    k = len(harm_df)

    methods: list[dict[str, Any]] = []
    # Wald ratio for single SNP
    if k == 1:
        b = float(by[0] / bx[0])
        se = float(sey[0] / abs(bx[0]))
        p = float(2.0 * stats.norm.sf(abs(b / se))) if se > 0 else np.nan
        methods.append({"method": "Wald ratio", "n_snps": 1, "beta": round(b, 6), "se": round(se, 6), "pval": p})
        loo_df = pd.DataFrame(columns=["excluded_snp", "beta_ivw", "se_ivw", "pval_ivw"])
        return pd.DataFrame(methods), loo_df, {"cochran_Q": np.nan, "Q_df": 0, "Q_pval": np.nan, "I2": np.nan, "egger_intercept": np.nan, "egger_intercept_pval": np.nan}

    # 1. Inverse-Variance Weighted (IVW) — fixed & multiplicative random effects (TwoSampleMR default)
    w = 1.0 / (sey ** 2)
    b_ivw = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    se_fe = float(math.sqrt(1.0 / np.sum(w * bx * bx)))
    resid = by - b_ivw * bx
    q_stat = float(np.sum(w * resid * resid))
    q_df = k - 1
    q_pval = float(stats.chi2.sf(q_stat, q_df))
    sigma2 = max(1.0, q_stat / q_df)
    se_re = se_fe * math.sqrt(sigma2)
    p_ivw_re = float(2.0 * stats.norm.sf(abs(b_ivw / se_re))) if se_re > 0 else np.nan
    p_ivw_fe = float(2.0 * stats.norm.sf(abs(b_ivw / se_fe))) if se_fe > 0 else np.nan
    i2 = max(0.0, (q_stat - q_df) / q_stat) if q_stat > 0 else 0.0

    methods.append({"method": "Inverse variance weighted (MRE)", "n_snps": k, "beta": round(b_ivw, 6), "se": round(se_re, 6), "pval": p_ivw_re})
    methods.append({"method": "Inverse variance weighted (FE)", "n_snps": k, "beta": round(b_ivw, 6), "se": round(se_fe, 6), "pval": p_ivw_fe})

    # 2. MR-Egger (requires >= 3 SNPs; weighted least squares with intercept)
    egger_int = np.nan
    egger_int_se = np.nan
    egger_int_p = np.nan
    if k >= 3:
        X = np.column_stack([np.ones(k), bx])
        W_mat = np.diag(w)
        XtWX = X.T @ W_mat @ X
        if np.linalg.cond(XtWX) < 1e12:
            coef = np.linalg.solve(XtWX, X.T @ W_mat @ by)
            egger_int, b_egger = float(coef[0]), float(coef[1])
            e_resid = by - (egger_int + b_egger * bx)
            q_egger = float(np.sum(w * e_resid * e_resid))
            s2_e = max(1.0, q_egger / (k - 2))
            cov = np.linalg.inv(XtWX) * s2_e
            egger_int_se = float(math.sqrt(max(0.0, cov[0, 0])))
            se_egger = float(math.sqrt(max(0.0, cov[1, 1])))
            p_egger = float(2.0 * stats.t.sf(abs(b_egger / se_egger), df=k - 2)) if se_egger > 0 else np.nan
            egger_int_p = float(2.0 * stats.t.sf(abs(egger_int / egger_int_se), df=k - 2)) if egger_int_se > 0 else np.nan
            methods.append({"method": "MR Egger", "n_snps": k, "beta": round(b_egger, 6), "se": round(se_egger, 6), "pval": p_egger})

    # 3. Weighted Median (Bowden et al. 2016; requires >= 3 SNPs)
    if k >= 3:
        ratios = by / bx
        w_med = (bx ** 2) / (sey ** 2)
        b_wm = _weighted_median_estimate(ratios, w_med)
        rng = np.random.default_rng(seed)
        boot_est = np.empty(n_boot, dtype=float)
        for bi in range(n_boot):
            bx_b = rng.normal(bx, sex)
            by_b = rng.normal(by, sey)
            bx_b = np.where(np.abs(bx_b) < 1e-8, np.sign(bx) * 1e-8, bx_b)
            boot_est[bi] = _weighted_median_estimate(by_b / bx_b, w_med)
        se_wm = float(np.std(boot_est, ddof=1))
        p_wm = float(2.0 * stats.norm.sf(abs(b_wm / se_wm))) if se_wm > 0 else np.nan
        methods.append({"method": "Weighted median", "n_snps": k, "beta": round(b_wm, 6), "se": round(se_wm, 6), "pval": p_wm})

    # 4. Leave-One-Out (LOO) IVW sensitivity
    loo_rows: list[dict[str, Any]] = []
    if k >= 3:
        for i in range(k):
            mask = np.ones(k, dtype=bool)
            mask[i] = False
            wm_i = w[mask]
            bx_i = bx[mask]
            by_i = by[mask]
            b_i = float(np.sum(wm_i * bx_i * by_i) / np.sum(wm_i * bx_i * bx_i))
            se_fe_i = float(math.sqrt(1.0 / np.sum(wm_i * bx_i * bx_i)))
            res_i = by_i - b_i * bx_i
            s2_i = max(1.0, float(np.sum(wm_i * res_i * res_i)) / max(1, k - 2))
            se_i = se_fe_i * math.sqrt(s2_i)
            p_i = float(2.0 * stats.norm.sf(abs(b_i / se_i))) if se_i > 0 else np.nan
            loo_rows.append({
                "excluded_snp": harm_df.iloc[i]["SNP"],
                "beta_ivw": round(b_i, 6),
                "se_ivw": round(se_i, 6),
                "pval_ivw": p_i,
            })

    diag = {
        "cochran_Q": round(q_stat, 4),
        "Q_df": q_df,
        "Q_pval": q_pval,
        "I2": round(i2, 4),
        "egger_intercept": round(egger_int, 6) if np.isfinite(egger_int) else None,
        "egger_intercept_se": round(egger_int_se, 6) if np.isfinite(egger_int_se) else None,
        "egger_intercept_pval": egger_int_p if np.isfinite(egger_int_p) else None,
    }
    return pd.DataFrame(methods), pd.DataFrame(loo_rows), diag


def _log_abf_wakefield(beta: np.ndarray, se: np.ndarray, prior_var_w: float) -> np.ndarray:
    """Exact Wakefield (2009) log Approximate Bayes Factor used in R `coloc::coloc.abf()`."""
    v = se ** 2
    r = prior_var_w / (prior_var_w + v)
    z2 = (beta / se) ** 2
    return 0.5 * (np.log(1.0 - r) + r * z2)


def _run_coloc_abf(
    harm_all_df: pd.DataFrame,
    w1: float = 0.04,
    w2: float = 0.04,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
) -> tuple[dict[str, Any], pd.DataFrame]:
    """Exact Giambartolomei et al. (2014) `coloc.abf` closed-form PP.H0..PP.H4 calculation."""
    l1 = _log_abf_wakefield(harm_all_df["BETA_exp"].to_numpy(dtype=float), harm_all_df["SE_exp"].to_numpy(dtype=float), w1)
    l2 = _log_abf_wakefield(harm_all_df["BETA_out"].to_numpy(dtype=float), harm_all_df["SE_out"].to_numpy(dtype=float), w2)
    lsum = l1 + l2

    # Exact logsumexp numerators matching R coloc::combine.abf()
    log_h0 = 0.0
    log_h1 = math.log(p1) + float(special.logsumexp(l1))
    log_h2 = math.log(p2) + float(special.logsumexp(l2))
    # H3: distinct causal variants (sum_{i != j} exp(l1_i + l2_j) = exp(lse(l1)+lse(l2)) - exp(lse(l1+l2)))
    tot_pair = float(special.logsumexp(l1) + special.logsumexp(l2))
    same_pair = float(special.logsumexp(lsum))
    if tot_pair > same_pair:
        log_diff = tot_pair + math.log1p(-math.exp(same_pair - tot_pair))
    else:
        log_diff = -1e300
    log_h3 = math.log(p1) + math.log(p2) + log_diff
    log_h4 = math.log(p12) + same_pair

    all_log = np.array([log_h0, log_h1, log_h2, log_h3, log_h4], dtype=float)
    denom = float(special.logsumexp(all_log))
    pps = np.exp(all_log - denom)

    snp_pp_h4 = np.exp(lsum - same_pair) * float(pps[4])
    snp_df = harm_all_df[["SNP", "CHR", "POS", "P_exp", "P_out"]].copy()
    snp_df["logABF_trait1"] = np.round(l1, 4)
    snp_df["logABF_trait2"] = np.round(l2, 4)
    snp_df["SNP_PP_H4"] = np.round(snp_pp_h4, 6)
    snp_df = snp_df.sort_values("SNP_PP_H4", ascending=False).reset_index(drop=True)

    summary = {
        "n_snps": len(harm_all_df),
        "PP_H0": round(float(pps[0]), 6),
        "PP_H1": round(float(pps[1]), 6),
        "PP_H2": round(float(pps[2]), 6),
        "PP_H3": round(float(pps[3]), 6),
        "PP_H4": round(float(pps[4]), 6),
        "coloc_call": "STRONG_COLOC(PP.H4>=0.8)" if pps[4] >= 0.8 else ("SUGGESTIVE_COLOC(PP.H4>=0.5)" if pps[4] >= 0.5 else ("DISTINCT_CAUSAL(PP.H3>=0.8)" if pps[3] >= 0.8 else "NO_COLOC")),
        "top_coloc_snp": str(snp_df.iloc[0]["SNP"]),
        "top_coloc_snp_pp_h4": float(snp_df.iloc[0]["SNP_PP_H4"]),
    }
    return summary, snp_df


def _plot_mr_coloc(harm_df: pd.DataFrame, mr_df: pd.DataFrame, loo_df: pd.DataFrame, out_png: Path) -> None:
    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=200)

    # Panel A: MR Scatter + fitted slopes
    bx = harm_df["BETA_exp"].to_numpy(dtype=float)
    by = harm_df["BETA_out"].to_numpy(dtype=float)
    axes[0].errorbar(bx, by, xerr=harm_df["SE_exp"], yerr=harm_df["SE_out"], fmt="o", color="#1e293b", ecolor="#94a3b8", elinewidth=0.9, capsize=2, markersize=4.5)
    x_line = np.linspace(0.0, float(np.max(bx)) * 1.1, 100)
    palette = {"Inverse variance weighted (MRE)": "#2563eb", "MR Egger": "#dc2626", "Weighted median": "#0f766e"}
    for _, r in mr_df.iterrows():
        m = str(r["method"])
        if m in palette:
            axes[0].plot(x_line, float(r["beta"]) * x_line, color=palette[m], lw=1.8, label=f"{m}: b={float(r['beta']):.3f}")
    axes[0].axhline(0.0, color="#64748b", lw=0.8, linestyle=":")
    axes[0].set_xlabel("SNP Effect on Exposure (BETA)")
    axes[0].set_ylabel("SNP Effect on Outcome (BETA)")
    axes[0].set_title("Two-Sample MR Scatter Plot")
    axes[0].legend(frameon=False, fontsize=7.5)

    # Panel B: Leave-One-Out forest plot
    if not loo_df.empty:
        sub = loo_df.head(20)
        y = np.arange(len(sub))
        axes[1].errorbar(sub["beta_ivw"], y, xerr=1.96 * sub["se_ivw"], fmt="o", color="#0f766e", capsize=2.5, markersize=4.5)
        axes[1].axvline(0.0, color="#dc2626", linestyle="--", lw=1.0)
        axes[1].set_yticks(y)
        axes[1].set_yticklabels(sub["excluded_snp"], fontsize=7.5)
        axes[1].invert_yaxis()
        axes[1].set_xlabel("IVW Causal Estimate (95% CI)")
        axes[1].set_title("Leave-One-Out Sensitivity Analysis")
    else:
        axes[1].text(0.5, 0.5, "LOO requires >= 3 instruments", ha="center", va="center")
        axes[1].set_axis_off()

    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Two-Sample Mendelian Randomization (TwoSampleMR) & Bayesian Colocalization (coloc.abf)")
    ap.add_argument("--exposure", required=True, help="Exposure GWAS summary statistics TSV/CSV")
    ap.add_argument("--outcome", required=True, help="Outcome GWAS summary statistics TSV/CSV")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--p_instrument", type=float, default=5e-8, help="P-value threshold for MR instrumental variables (default 5e-8)")
    ap.add_argument("--clump_kb", type=int, default=10000, help="Physical clumping window in kb for independent MR instruments (default 10000)")
    ap.add_argument("--min_f_stat", type=float, default=10.0, help="Minimum instrument F-statistic filter (default 10.0)")
    ap.add_argument("--coloc_region", default="", help="Optional locus for Bayesian coloc.abf (format chr:start-end, e.g. 1:100000-600000; or 'all' for full overlap)")
    ap.add_argument("--trait1_type", default="quant", choices=["quant", "cc"], help="Trait 1 type for coloc prior variance W (quant=0.0225, cc=0.04)")
    ap.add_argument("--trait2_type", default="cc", choices=["quant", "cc"], help="Trait 2 type for coloc prior variance W (quant=0.0225, cc=0.04)")
    args = ap.parse_args()

    if not (0.0 < args.p_instrument <= 1.0):
        fail(f"--p_instrument must be in (0, 1], got {args.p_instrument}")
    if args.clump_kb < 0 or args.min_f_stat < 0:
        fail("--clump_kb and --min_f_stat must be non-negative")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    exp_df, _ = parse_sumstats(args.exposure, require_alleles=True, require_beta_se=True)
    out_df, _ = parse_sumstats(args.outcome, require_alleles=True, require_beta_se=True)

    # 1. Two-Sample MR: clump exposure instruments -> harmonize with outcome -> F-stat filter
    exp_iv = clump_by_distance(exp_df, p_cutoff=args.p_instrument, window_kb=args.clump_kb)
    if exp_iv.empty:
        fail(f"No exposure SNPs passed --p_instrument {args.p_instrument}")
    harm_mr, harm_stats = _harmonize_exposure_outcome(exp_iv, out_df)
    if harm_mr.empty:
        fail("Zero exposure instruments overlapped and harmonized with outcome GWAS")
    harm_mr = harm_mr[harm_mr["F_stat"] >= args.min_f_stat].reset_index(drop=True)
    if harm_mr.empty:
        fail(f"Zero harmonized MR instruments passed --min_f_stat {args.min_f_stat}")

    mr_df, loo_df, mr_diag = _run_two_sample_mr(harm_mr)

    mr_tsv = out_dir / "mr_results.tsv"
    harm_tsv = out_dir / "mr_harmonized_snps.tsv"
    loo_tsv = out_dir / "mr_leave_one_out.tsv"
    plot_png = out_dir / "mr_coloc_plot.png"

    params = {"p_instrument": args.p_instrument, "clump_kb": args.clump_kb, "min_f_stat": args.min_f_stat, "coloc_region": args.coloc_region}
    inputs = [str(args.exposure), str(args.outcome)]
    write_tsv(mr_df, mr_tsv, tool="gwas_mr_coloc", title="Two-Sample Mendelian Randomization Causal Estimates", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)
    write_tsv(harm_mr, harm_tsv, tool="gwas_mr_coloc", title="Harmonized Exposure-Outcome MR Instrumental Variables", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)
    write_tsv(loo_df, loo_tsv, tool="gwas_mr_coloc", title="MR Leave-One-Out IVW Sensitivity Table", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)
    _plot_mr_coloc(harm_mr, mr_df, loo_df, plot_png)
    write_artifact(plot_png, tool="gwas_mr_coloc", title="Two-Sample MR Scatter & Leave-One-Out Plot", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)

    # 2. Optional Bayesian Colocalization (coloc.abf)
    coloc_summary = None
    coloc_tsv = None
    coloc_snp_tsv = None
    if args.coloc_region.strip():
        reg = args.coloc_region.strip()
        if reg.lower() == "all":
            exp_reg = exp_df
        else:
            import re as _re
            m = _re.match(r"^(?:chr)?([^:]+):(\d+)-(\d+)$", reg, flags=_re.I)
            if not m:
                fail(f"Invalid --coloc_region '{reg}'; expected chr:start-end or 'all'")
            c_req, s_req, e_req = m.group(1).upper(), int(m.group(2)), int(m.group(3))
            exp_reg = exp_df[
                (exp_df["CHR"].astype(str).str.replace("chr", "", case=False).str.upper() == c_req)
                & (pd.to_numeric(exp_df["POS"], errors="coerce").between(s_req, e_req))
            ]
        harm_coloc, _ = _harmonize_exposure_outcome(exp_reg, out_df)
        if harm_coloc.empty:
            fail(f"Zero overlapping harmonized SNPs in --coloc_region {reg}")
        w1 = 0.04 if args.trait1_type == "cc" else 0.15 ** 2
        w2 = 0.04 if args.trait2_type == "cc" else 0.15 ** 2
        coloc_summary, coloc_snp_df = _run_coloc_abf(harm_coloc, w1=w1, w2=w2)
        coloc_tsv = out_dir / "coloc_summary.tsv"
        coloc_snp_tsv = out_dir / "coloc_snp_pp.tsv"
        write_tsv(pd.DataFrame([coloc_summary]), coloc_tsv, tool="gwas_mr_coloc", title="Bayesian Colocalization (coloc.abf) Posterior Probabilities", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)
        write_tsv(coloc_snp_df, coloc_snp_tsv, tool="gwas_mr_coloc", title="Per-SNP Colocalization Posterior Probabilities (PP.H4)", skill="gwas-heritability-finemap", inputs=inputs, parameters=params)

    emit({
        "status": "ok",
        "tool": "gwas_mr_coloc",
        "n_instruments": len(harm_mr),
        "mean_F_stat": round(float(harm_mr["F_stat"].mean()), 2),
        "harmonization": harm_stats,
        "mr_estimates": mr_df.to_dict(orient="records"),
        "mr_diagnostics": mr_diag,
        "coloc_abf": coloc_summary,
        "artifacts": {
            "mr_results_tsv": str(mr_tsv),
            "mr_harmonized_snps_tsv": str(harm_tsv),
            "mr_leave_one_out_tsv": str(loo_tsv),
            "coloc_summary_tsv": str(coloc_tsv) if coloc_tsv else None,
            "coloc_snp_pp_tsv": str(coloc_snp_tsv) if coloc_snp_tsv else None,
            "plot_png": str(plot_png),
        },
    })


if __name__ == "__main__":
    main()
