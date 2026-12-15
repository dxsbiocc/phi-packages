#!/usr/bin/env python3
"""Bidirectional Two-Sample Mendelian Randomization & MR-Steiger Directionality Test.

Tests causal directionality between Trait X and Trait Y by executing symmetric
Forward (X -> Y) and Reverse (Y -> X) Two-Sample MR alongside Hemani et al. (2017)
MR-Steiger directionality testing and per-SNP Steiger filtering.

Methodological references:
  - Hemani, G., Tilling, K. & Davey Smith, G. Orienting the causal relationship
    between imprecisely measured traits using GWAS summary data.
    PLoS Genetics 13, e1007081 (2017). (MR-Steiger Fisher-z directionality & filtering)
  - Burgess, S., Butterworth, A. & Thompson, S. G. Mendelian randomization analysis
    with multiple genetic variants using summarized data.
    Genetic Epidemiology 37, 658-665 (2013). (Inverse-Variance Weighted MR)
  - Bowden, J. et al. Consistent estimation in Mendelian randomization with some
    invalid instruments using a weighted median estimator.
    Genetic Epidemiology 40, 304-314 (2016). (Weighted Median MR)
  - Bowden, J., Davey Smith, G. & Burgess, S. Mendelian randomization with invalid
    instruments: effect estimation and bias detection through Egger regression.
    Int. J. Epidemiol. 44, 512-525 (2015). (MR-Egger & intercept pleiotropy test)
"""
from __future__ import annotations

import argparse
import math
import os
import sys
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(PLUGIN_ROOT / "lib"))

from _common import (  # noqa: E402
    clump_by_distance,
    emit,
    fail,
    is_palindromic,
    read_summary_stats,
    strand_flip,
    write_artifact,
)


def _clean_json(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, dict):
        return {str(k): _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean_json(v) for v in obj]
    return str(obj)


def _harmonize_pair(
    exp_iv: pd.DataFrame,
    out_df: pd.DataFrame,
    drop_palindromic: bool,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Harmonize clumped exposure IVs against outcome summary statistics."""
    merged = exp_iv.merge(out_df, on="SNP", how="inner", suffixes=("_exp", "_out"))
    counts = {"matched_raw": int(len(merged)), "kept": 0, "flipped": 0, "dropped_palindromic": 0, "dropped_mismatch": 0}
    if merged.empty:
        return pd.DataFrame(), counts

    rows: list[dict[str, Any]] = []
    for _, r in merged.iterrows():
        e_ea, e_oa = str(r["EA_exp"]), str(r["OA_exp"])
        o_ea, o_oa = str(r["EA_out"]), str(r["OA_out"])
        e_eaf = float(r["EAF_exp"]) if pd.notna(r["EAF_exp"]) else np.nan
        o_eaf = float(r["EAF_out"]) if pd.notna(r["EAF_out"]) else np.nan

        sign: int | None = None
        if is_palindromic(e_ea, e_oa):
            if drop_palindromic:
                counts["dropped_palindromic"] += 1
                continue
            if {e_ea, e_oa} != {o_ea, o_oa}:
                counts["dropped_mismatch"] += 1
                continue
            if np.isfinite(e_eaf) and np.isfinite(o_eaf) and abs(e_eaf - 0.5) > 0.08 and abs(o_eaf - 0.5) > 0.08:
                sign = 1 if ((e_eaf > 0.5) == (o_eaf > 0.5)) else -1
            else:
                counts["dropped_palindromic"] += 1
                continue
        else:
            if e_ea == o_ea and e_oa == o_oa:
                sign = 1
            elif e_ea == o_oa and e_oa == o_ea:
                sign = -1
            else:
                fe_ea, fe_oa = strand_flip(e_ea), strand_flip(e_oa)
                if fe_ea == o_ea and fe_oa == o_oa:
                    sign = 1
                elif fe_ea == o_oa and fe_oa == o_ea:
                    sign = -1
                else:
                    counts["dropped_mismatch"] += 1
                    continue

        if sign == -1:
            counts["flipped"] += 1
        b_exp = float(r["BETA_exp"])
        se_exp = float(r["SE_exp"])
        b_out = float(sign) * float(r["BETA_out"])
        se_out = float(r["SE_out"])

        # Orient exposure effect to be positive (standard TwoSampleMR convention)
        if b_exp < 0:
            b_exp = -b_exp
            b_out = -b_out

        rows.append(
            {
                "SNP": str(r["SNP"]),
                "EA": e_ea,
                "OA": e_oa,
                "beta_exp": b_exp,
                "se_exp": se_exp,
                "p_exp": float(r["P_exp"]),
                "n_exp": float(r["N_exp"]) if pd.notna(r["N_exp"]) else np.nan,
                "beta_out": b_out,
                "se_out": se_out,
                "p_out": float(r["P_out"]),
                "n_out": float(r["N_out"]) if pd.notna(r["N_out"]) else np.nan,
            }
        )
    counts["kept"] = len(rows)
    return pd.DataFrame(rows), counts


def _snp_r2(beta: np.ndarray, se: np.ndarray, n: np.ndarray) -> np.ndarray:
    """Hemani et al. (2017) summary-statistics variance explained R^2 = Z^2 / (Z^2 + N)."""
    z2 = (beta / se) ** 2
    return np.clip(z2 / (z2 + np.maximum(n, 4.0)), 1e-12, 0.999999)


def _fisher_z_test(r2_exp: float, r2_out: float, n_exp: float, n_out: float) -> tuple[float, float]:
    """Fisher z-test comparing r_exp vs r_out (Hemani et al. 2017)."""
    r1 = math.sqrt(max(1e-12, min(r2_exp, 0.999999)))
    r2 = math.sqrt(max(1e-12, min(r2_out, 0.999999)))
    z1 = math.atanh(r1)
    z2 = math.atanh(r2)
    se = math.sqrt(1.0 / max(n_exp - 3.0, 1.0) + 1.0 / max(n_out - 3.0, 1.0))
    z_stat = (z1 - z2) / se
    p_val = float(max(2.0 * stats.norm.sf(abs(z_stat)), 1e-300))
    return float(z_stat), p_val


def _weighted_median_est(ratios: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(ratios)
    r_s = ratios[order]
    w_s = weights[order]
    w_s = w_s / np.sum(w_s)
    cum = np.cumsum(w_s) - 0.5 * w_s
    return float(np.interp(0.5, cum, r_s))


def _fit_mr_estimators(
    df: pd.DataFrame,
    n_boot: int,
    seed: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Run IVW (MRE/FE or Wald), Weighted Median, and MR-Egger on harmonized IVs."""
    k = int(len(df))
    if k == 0:
        return [], {"n_snps": 0, "cochran_q": np.nan, "q_df": 0, "q_p": np.nan, "i2": np.nan, "egger_intercept": np.nan, "egger_intercept_p": np.nan}

    bx = df["beta_exp"].to_numpy(dtype=float)
    sx = df["se_exp"].to_numpy(dtype=float)
    by = df["beta_out"].to_numpy(dtype=float)
    sy = df["se_out"].to_numpy(dtype=float)

    results: list[dict[str, Any]] = []
    if k == 1:
        b = float(by[0] / bx[0])
        se = float(sy[0] / abs(bx[0]))
        p = float(max(2.0 * stats.norm.sf(abs(b / se)), 1e-300))
        results.append(
            {
                "method": "Wald ratio",
                "n_snps": 1,
                "beta": b,
                "se": se,
                "ci_low": b - 1.959963984540054 * se,
                "ci_high": b + 1.959963984540054 * se,
                "pvalue": p,
            }
        )
        return results, {"n_snps": 1, "cochran_q": np.nan, "q_df": 0, "q_p": np.nan, "i2": np.nan, "egger_intercept": np.nan, "egger_intercept_p": np.nan}

    # IVW (Multiplicative Random-Effects when Q/df > 1, else Fixed-Effects)
    w = 1.0 / (sy ** 2)
    denom = float(np.sum(w * (bx ** 2)))
    b_ivw = float(np.sum(w * bx * by) / denom)
    se_fe = float(math.sqrt(1.0 / denom))
    q_stat = float(np.sum(w * ((by - b_ivw * bx) ** 2)))
    q_df = k - 1
    q_p = float(stats.chi2.sf(q_stat, q_df))
    i2 = float(max(0.0, (q_stat - q_df) / q_stat)) if q_stat > 0 else 0.0
    phi = max(1.0, q_stat / q_df)
    se_mre = float(se_fe * math.sqrt(phi))
    p_mre = float(max(2.0 * stats.norm.sf(abs(b_ivw / se_mre)), 1e-300))
    ivw_label = "IVW (MRE)" if phi > 1.0 else "IVW (FE)"
    results.append(
        {
            "method": ivw_label,
            "n_snps": k,
            "beta": b_ivw,
            "se": se_mre,
            "ci_low": b_ivw - 1.959963984540054 * se_mre,
            "ci_high": b_ivw + 1.959963984540054 * se_mre,
            "pvalue": p_mre,
        }
    )

    egger_int = np.nan
    egger_int_p = np.nan
    if k >= 3:
        # Weighted Median with parametric bootstrap SE (Bowden et al. 2016)
        ratios = by / bx
        wm_w = (bx / sy) ** 2
        b_wm = _weighted_median_est(ratios, wm_w)
        rng = np.random.default_rng(seed)
        bx_b = rng.normal(bx[:, None], sx[:, None], size=(k, n_boot))
        by_b = rng.normal(by[:, None], sy[:, None], size=(k, n_boot))
        boot_vals = np.empty(n_boot, dtype=float)
        for j in range(n_boot):
            col_b = bx_b[:, j]
            denom_b = np.where(col_b >= 0.0, np.maximum(col_b, 1e-8), np.minimum(col_b, -1e-8))
            boot_vals[j] = _weighted_median_est(by_b[:, j] / denom_b, wm_w)
        se_wm = float(np.std(boot_vals, ddof=1))
        p_wm = float(max(2.0 * stats.norm.sf(abs(b_wm / se_wm)), 1e-300)) if se_wm > 0 else np.nan
        results.append(
            {
                "method": "Weighted Median",
                "n_snps": k,
                "beta": b_wm,
                "se": se_wm,
                "ci_low": b_wm - 1.959963984540054 * se_wm,
                "ci_high": b_wm + 1.959963984540054 * se_wm,
                "pvalue": p_wm,
            }
        )

        # MR-Egger (Bowden et al. 2015) with WLS and MRE residual scaling
        X = np.column_stack([np.ones(k), bx])
        W = np.diag(w)
        xtwx = X.T @ W @ X
        if np.linalg.cond(xtwx) < 1e12:
            cov_base = np.linalg.inv(xtwx)
            coef = cov_base @ (X.T @ W @ by)
            resid = by - X @ coef
            rss_eg = float(np.sum(w * (resid ** 2)))
            sigma2_eg = max(1.0, rss_eg / max(1, k - 2))
            cov_eg = cov_base * sigma2_eg
            egger_int = float(coef[0])
            se_int = float(math.sqrt(max(cov_eg[0, 0], 1e-30)))
            b_eg = float(coef[1])
            se_eg = float(math.sqrt(max(cov_eg[1, 1], 1e-30)))
            egger_int_p = float(max(2.0 * stats.t.sf(abs(egger_int / se_int), df=k - 2), 1e-300))
            p_eg = float(max(2.0 * stats.t.sf(abs(b_eg / se_eg), df=k - 2), 1e-300))
            results.append(
                {
                    "method": "MR-Egger",
                    "n_snps": k,
                    "beta": b_eg,
                    "se": se_eg,
                    "ci_low": b_eg - 1.959963984540054 * se_eg,
                    "ci_high": b_eg + 1.959963984540054 * se_eg,
                    "pvalue": p_eg,
                }
            )

    diag = {
        "n_snps": k,
        "cochran_q": q_stat,
        "q_df": q_df,
        "q_p": q_p,
        "i2": i2,
        "egger_intercept": egger_int,
        "egger_intercept_p": egger_int_p,
    }
    return results, diag


def _run_direction(
    direction_label: str,
    exp_df: pd.DataFrame,
    out_df: pd.DataFrame,
    p_instrument: float,
    clump_kb: int,
    min_f_stat: float,
    apply_steiger_filter: bool,
    drop_palindromic: bool,
    n_boot: int,
    seed: int,
) -> tuple[list[dict[str, Any]], pd.DataFrame, dict[str, Any]]:
    """Execute one MR direction with clumping, harmonization, Steiger filtering, and estimation."""
    clumped = clump_by_distance(exp_df, p_cutoff=p_instrument, clump_kb=clump_kb)
    harm, harm_counts = _harmonize_pair(clumped, out_df, drop_palindromic=drop_palindromic)
    if harm.empty:
        return [], pd.DataFrame(), {
            "direction": direction_label,
            "n_clumped": int(len(clumped)),
            "n_harmonized": 0,
            "n_after_f_filter": 0,
            "n_steiger_removed": 0,
            "n_final_snps": 0,
            "mean_f_stat": np.nan,
            "r2_exp_total": np.nan,
            "r2_out_total": np.nan,
            "steiger_correct_direction": None,
            "steiger_z": np.nan,
            "steiger_p": np.nan,
            "primary_ivw_beta": np.nan,
            "primary_ivw_se": np.nan,
            "primary_ivw_p": np.nan,
            "unfiltered_ivw_beta": np.nan,
            "unfiltered_ivw_p": np.nan,
            "harmonization_counts": harm_counts,
        }

    # Instrument F-statistic filter (also require non-zero beta_exp)
    harm["f_stat"] = (harm["beta_exp"] / harm["se_exp"]) ** 2
    harm = harm[(harm["beta_exp"].abs() > 1e-12) & (harm["f_stat"] >= min_f_stat)].copy().reset_index(drop=True)
    n_after_f = int(len(harm))
    if harm.empty:
        return [], pd.DataFrame(), {
            "direction": direction_label,
            "n_clumped": int(len(clumped)),
            "n_harmonized": int(harm_counts["kept"]),
            "n_after_f_filter": 0,
            "n_steiger_removed": 0,
            "n_final_snps": 0,
            "mean_f_stat": np.nan,
            "r2_exp_total": np.nan,
            "r2_out_total": np.nan,
            "steiger_correct_direction": None,
            "steiger_z": np.nan,
            "steiger_p": np.nan,
            "primary_ivw_beta": np.nan,
            "primary_ivw_se": np.nan,
            "primary_ivw_p": np.nan,
            "unfiltered_ivw_beta": np.nan,
            "unfiltered_ivw_p": np.nan,
            "harmonization_counts": harm_counts,
        }

    # Unfiltered IVW for sensitivity comparison
    unfilt_res, _ = _fit_mr_estimators(harm, n_boot=max(200, min(n_boot, 400)), seed=seed)
    unfilt_ivw = unfilt_res[0] if unfilt_res else {}

    # Per-SNP Steiger R^2 and Fisher-z test
    n_exp_arr = harm["n_exp"].to_numpy(dtype=float)
    n_out_arr = harm["n_out"].to_numpy(dtype=float)
    has_n = bool(np.all(np.isfinite(n_exp_arr) & (n_exp_arr > 3)) and np.all(np.isfinite(n_out_arr) & (n_out_arr > 3)))
    if not has_n:
        fail(
            f"Direction '{direction_label}' requires valid sample sizes N for both traits "
            "(provide N column in summary statistics or --n1 / --n2) to run MR-Steiger."
        )

    r2_exp = _snp_r2(harm["beta_exp"].to_numpy(dtype=float), harm["se_exp"].to_numpy(dtype=float), n_exp_arr)
    r2_out = _snp_r2(harm["beta_out"].to_numpy(dtype=float), harm["se_out"].to_numpy(dtype=float), n_out_arr)
    harm["direction"] = direction_label
    harm["r2_exp"] = r2_exp
    harm["r2_out"] = r2_out
    harm["steiger_dir_true"] = r2_exp >= r2_out

    sz_list = []
    sp_list = []
    for i in range(len(harm)):
        sz, sp = _fisher_z_test(float(r2_exp[i]), float(r2_out[i]), float(n_exp_arr[i]), float(n_out_arr[i]))
        sz_list.append(sz)
        sp_list.append(sp)
    harm["steiger_z"] = sz_list
    harm["steiger_p"] = sp_list
    harm["steiger_kept"] = harm["steiger_dir_true"] if apply_steiger_filter else True

    n_removed = int((~harm["steiger_kept"]).sum())
    used = harm[harm["steiger_kept"]].copy().reset_index(drop=True)

    # Global Steiger test on kept IVs (or all IVs if all were removed)
    ref_for_global = used if not used.empty else harm
    r2_exp_tot = float(min(np.sum(ref_for_global["r2_exp"]), 0.999999))
    r2_out_tot = float(min(np.sum(ref_for_global["r2_out"]), 0.999999))
    n_exp_med = float(np.median(ref_for_global["n_exp"]))
    n_out_med = float(np.median(ref_for_global["n_out"]))
    global_sz, global_sp = _fisher_z_test(r2_exp_tot, r2_out_tot, n_exp_med, n_out_med)
    global_dir_true = bool(r2_exp_tot > r2_out_tot)

    mr_rows, diag = _fit_mr_estimators(used, n_boot=n_boot, seed=seed)
    for row in mr_rows:
        row["direction"] = direction_label
        row["steiger_filtered"] = bool(apply_steiger_filter)
        row["cochran_q"] = diag["cochran_q"]
        row["q_p"] = diag["q_p"]
        row["i2"] = diag["i2"]
        row["egger_intercept"] = diag["egger_intercept"]
        row["egger_intercept_p"] = diag["egger_intercept_p"]

    prim = mr_rows[0] if mr_rows else {}
    summary = {
        "direction": direction_label,
        "n_clumped": int(len(clumped)),
        "n_harmonized": int(harm_counts["kept"]),
        "n_after_f_filter": n_after_f,
        "n_steiger_removed": n_removed,
        "n_final_snps": int(len(used)),
        "mean_f_stat": float(used["f_stat"].mean()) if not used.empty else np.nan,
        "r2_exp_total": r2_exp_tot,
        "r2_out_total": r2_out_tot,
        "steiger_correct_direction": global_dir_true,
        "steiger_z": global_sz,
        "steiger_p": global_sp,
        "primary_method": prim.get("method"),
        "primary_ivw_beta": prim.get("beta", np.nan),
        "primary_ivw_se": prim.get("se", np.nan),
        "primary_ivw_p": prim.get("pvalue", np.nan),
        "unfiltered_ivw_beta": unfilt_ivw.get("beta", np.nan),
        "unfiltered_ivw_p": unfilt_ivw.get("pvalue", np.nan),
        "cochran_q": diag["cochran_q"],
        "q_p": diag["q_p"],
        "i2": diag["i2"],
        "egger_intercept": diag["egger_intercept"],
        "egger_intercept_p": diag["egger_intercept_p"],
        "harmonization_counts": harm_counts,
    }
    return mr_rows, harm, summary


def _classify_architecture(
    fwd: dict[str, Any],
    rev: dict[str, Any],
    t1_name: str,
    t2_name: str,
    alpha: float,
) -> str:
    f_p = fwd.get("primary_ivw_p")
    r_p = rev.get("primary_ivw_p")
    f_sig = f_p is not None and np.isfinite(f_p) and f_p < alpha
    r_sig = r_p is not None and np.isfinite(r_p) and r_p < alpha
    f_st = bool(fwd.get("steiger_correct_direction"))
    r_st = bool(rev.get("steiger_correct_direction"))
    f_valid = f_sig and f_st
    r_valid = r_sig and r_st

    if f_valid and r_valid:
        return f"Bidirectional ({t1_name} <-> {t2_name})"
    if f_valid:
        return f"Unidirectional ({t1_name} -> {t2_name})"
    if r_valid:
        return f"Unidirectional ({t2_name} -> {t1_name})"
    if f_sig and not f_st:
        return f"Likely reverse-confounded ({t1_name} -> {t2_name} failed Steiger)"
    if r_sig and not r_st:
        return f"Likely reverse-confounded ({t2_name} -> {t1_name} failed Steiger)"
    return "No significant causal effect"


def _plot_overview(
    mr_df: pd.DataFrame,
    snps_df: pd.DataFrame,
    out_png: Path,
    arch_label: str,
    fwd_label: str,
    rev_label: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 180,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 9.2,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Forest plot of Forward vs Reverse MR estimators
    ax = axes[0]
    if not mr_df.empty:
        plot_mr = mr_df.iloc[::-1].reset_index(drop=True)
        y_pos = np.arange(len(plot_mr))
        for i, row in plot_mr.iterrows():
            col = "#1f618d" if row["direction"] == fwd_label else "#b9770e"
            b = float(row["beta"])
            lo = float(row["ci_low"])
            hi = float(row["ci_high"])
            pv = float(row["pvalue"]) if pd.notna(row["pvalue"]) else np.nan
            if np.isfinite(b) and np.isfinite(lo) and np.isfinite(hi):
                ax.errorbar(
                    b,
                    y_pos[i],
                    xerr=[[max(0.0, b - lo)], [max(0.0, hi - b)]],
                    fmt="o",
                    color=col,
                    ecolor=col,
                    elinewidth=1.8,
                    capsize=3.5,
                    markersize=6.5,
                )
                p_txt = (f"P={pv:.2e}" if pv < 0.001 else f"P={pv:.3f}") if np.isfinite(pv) else "P=NA"
                ax.text(hi + 0.03 * max(0.2, abs(hi - lo)), y_pos[i], p_txt, va="center", fontsize=7.8, color="#334155")
        ax.axvline(0.0, color="#475569", lw=0.9, ls="--")
        ax.margins(x=0.22)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([f"{r['direction']}\n{r['method']} (n={int(r['n_snps'])})" for _, r in plot_mr.iterrows()], fontsize=8.0)
        ax.set_xlabel("Causal Effect Estimate (Beta, 95% CI)")
    else:
        ax.text(0.5, 0.5, "No estimable MR instruments", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("A. Bidirectional MR Causal Estimates", fontweight="bold")
    ax.grid(axis="x", alpha=0.25, ls=":")

    # Panel B: Per-SNP Steiger R^2 scatter
    ax2 = axes[1]
    if not snps_df.empty:
        kept_fwd = snps_df[(snps_df["direction"] == fwd_label) & snps_df["steiger_kept"]]
        kept_rev = snps_df[(snps_df["direction"] == rev_label) & snps_df["steiger_kept"]]
        rem_all = snps_df[~snps_df["steiger_kept"]]

        if not kept_fwd.empty:
            ax2.scatter(kept_fwd["r2_exp"], kept_fwd["r2_out"], s=34, color="#1f618d", alpha=0.85, label=f"{fwd_label} kept")
        if not kept_rev.empty:
            ax2.scatter(kept_rev["r2_exp"], kept_rev["r2_out"], s=34, color="#b9770e", alpha=0.85, marker="s", label=f"{rev_label} kept")
        if not rem_all.empty:
            ax2.scatter(rem_all["r2_exp"], rem_all["r2_out"], s=44, color="#c0392b", marker="x", linewidths=1.5, label="Steiger filtered")

        lim = float(max(snps_df["r2_exp"].max(), snps_df["r2_out"].max()) * 1.15)
        lim = max(lim, 1e-4)
        ax2.plot([0, lim], [0, lim], color="#64748b", lw=1.0, ls="--", label="R2_exp = R2_out")
        ax2.set_xlim(0, lim)
        ax2.set_ylim(0, lim)
        ax2.set_xlabel("Instrument Variance Explained in Exposure (R²_exp)")
        ax2.set_ylabel("Instrument Variance Explained in Outcome (R²_out)")
        ax2.legend(frameon=False, fontsize=7.8, loc="upper left")
    else:
        ax2.text(0.5, 0.5, "No Steiger SNPs", ha="center", va="center", transform=ax2.transAxes)
    ax2.set_title("B. MR-Steiger Directionality & Filtering", fontweight="bold")
    ax2.grid(alpha=0.25, ls=":")

    fig.suptitle(f"Bidirectional MR & Steiger Architecture: {arch_label}", fontsize=11, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run Bidirectional Two-Sample MR with Hemani et al. (2017) MR-Steiger directionality test."
    )
    parser.add_argument("--trait1", required=True, help="Trait 1 (X) GWAS summary statistics TSV/CSV.")
    parser.add_argument("--trait2", required=True, help="Trait 2 (Y) GWAS summary statistics TSV/CSV.")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--trait1_name", default="Trait_X", help="Label for Trait 1 (default Trait_X).")
    parser.add_argument("--trait2_name", default="Trait_Y", help="Label for Trait 2 (default Trait_Y).")
    parser.add_argument("--n1", type=int, default=None, help="Optional fallback sample size N for Trait 1.")
    parser.add_argument("--n2", type=int, default=None, help="Optional fallback sample size N for Trait 2.")
    parser.add_argument("--p_instrument", type=float, default=5e-8, help="IV selection P-value cutoff (default 5e-8).")
    parser.add_argument("--clump_kb", type=int, default=10000, help="Distance clumping window in kb (default 10000).")
    parser.add_argument("--min_f_stat", type=float, default=10.0, help="Minimum F-statistic filter (default 10.0).")
    parser.add_argument("--alpha", type=float, default=0.05, help="Significance threshold for causal classification (default 0.05).")
    parser.add_argument(
        "--apply_steiger_filter",
        nargs="?",
        const="true",
        default="true",
        help="Filter SNPs with R2_out > R2_exp before MR estimation (true/false, default true).",
    )
    parser.add_argument(
        "--drop_palindromic",
        nargs="?",
        const="true",
        default="false",
        help="Drop all palindromic SNPs (true/false, default false).",
    )
    parser.add_argument("--n_boot", type=int, default=1000, help="Bootstrap draws for Weighted Median SE (default 1000).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default 42).")
    args = parser.parse_args()

    apply_filter = str(args.apply_steiger_filter).strip().lower() in {"true", "1", "yes", "y"}
    drop_pal = str(args.drop_palindromic).strip().lower() in {"true", "1", "yes", "y"}
    if not (0.0 < args.p_instrument <= 1.0):
        fail("--p_instrument must be in (0, 1]")
    if args.clump_kb < 0:
        fail("--clump_kb must be >= 0")
    if args.min_f_stat < 0:
        fail("--min_f_stat must be >= 0")
    if args.n_boot < 200:
        fail("--n_boot must be >= 200")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t1_df, t1_scale = read_summary_stats(args.trait1, default_n=args.n1)
    t2_df, t2_scale = read_summary_stats(args.trait2, default_n=args.n2)

    fwd_label = f"{args.trait1_name} -> {args.trait2_name}"
    rev_label = f"{args.trait2_name} -> {args.trait1_name}"

    fwd_rows, fwd_snps, fwd_sum = _run_direction(
        fwd_label,
        t1_df,
        t2_df,
        p_instrument=args.p_instrument,
        clump_kb=args.clump_kb,
        min_f_stat=args.min_f_stat,
        apply_steiger_filter=apply_filter,
        drop_palindromic=drop_pal,
        n_boot=args.n_boot,
        seed=args.seed,
    )
    rev_rows, rev_snps, rev_sum = _run_direction(
        rev_label,
        t2_df,
        t1_df,
        p_instrument=args.p_instrument,
        clump_kb=args.clump_kb,
        min_f_stat=args.min_f_stat,
        apply_steiger_filter=apply_filter,
        drop_palindromic=drop_pal,
        n_boot=args.n_boot,
        seed=args.seed + 1,
    )

    arch = _classify_architecture(fwd_sum, rev_sum, args.trait1_name, args.trait2_name, alpha=args.alpha)

    mr_df = pd.DataFrame(fwd_rows + rev_rows)
    snps_df = pd.concat([df for df in (fwd_snps, rev_snps) if not df.empty], ignore_index=True) if (not fwd_snps.empty or not rev_snps.empty) else pd.DataFrame()

    res_tsv = out_dir / "bidirectional_mr_results.tsv"
    snps_tsv = out_dir / "bidirectional_steiger_snps.tsv"
    fig_png = out_dir / "bidirectional_steiger_overview.png"

    mr_df.to_csv(res_tsv, sep="\t", index=False)
    snps_df.to_csv(snps_tsv, sep="\t", index=False)

    params_rec = {
        "trait1_name": args.trait1_name,
        "trait2_name": args.trait2_name,
        "p_instrument": args.p_instrument,
        "clump_kb": args.clump_kb,
        "min_f_stat": args.min_f_stat,
        "apply_steiger_filter": apply_filter,
        "drop_palindromic": bool(drop_pal),
        "n_boot": args.n_boot,
        "seed": args.seed,
    }
    in_paths = [args.trait1, args.trait2]

    write_artifact(
        res_tsv,
        tool="mr:bidirectional_steiger",
        title=f"Bidirectional MR Results ({args.trait1_name} <-> {args.trait2_name})",
        inputs=in_paths,
        parameters=params_rec,
        shape=mr_df.shape,
    )
    write_artifact(
        snps_tsv,
        tool="mr:bidirectional_steiger",
        title="Bidirectional MR-Steiger Per-SNP Instrument Table",
        inputs=in_paths,
        parameters=params_rec,
        shape=snps_df.shape,
    )
    _plot_overview(mr_df, snps_df, fig_png, arch, fwd_label, rev_label)
    write_artifact(
        fig_png,
        tool="mr:bidirectional_steiger",
        title=f"Bidirectional MR & Steiger Directionality Overview ({arch})",
        inputs=in_paths,
        parameters=params_rec,
    )

    emit(
        _clean_json(
            {
                "method": "Bidirectional Two-Sample MR + MR-Steiger (Hemani et al. PLoS Genet 2017)",
                "causal_architecture": arch,
                "trait1_effect_scale": t1_scale,
                "trait2_effect_scale": t2_scale,
                "forward": fwd_sum,
                "reverse": rev_sum,
                "outputs": {
                    "bidirectional_mr_results": str(res_tsv),
                    "bidirectional_steiger_snps": str(snps_tsv),
                    "overview_plot": str(fig_png),
                },
            }
        )
    )


if __name__ == "__main__":
    main()
