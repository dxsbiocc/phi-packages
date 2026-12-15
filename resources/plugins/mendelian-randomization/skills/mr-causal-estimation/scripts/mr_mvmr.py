#!/usr/bin/env python3
"""
Multivariable Mendelian Randomization (MVMR) & Sanderson-Windmeijer Conditional F-Statistics.

Implements Sanderson et al. (Int. J. Epidemiol. 2019; Stat. Med. 2021, WSpiller/MVMR):
  1. Estimates direct causal effects of K >= 2 correlated exposures simultaneously
     via inverse-variance weighted WLS (multiplicative random-effects MVMR-IVW
     scaling residual dispersion phi = max(1, Q_A / (J - K))), with strict
     collinearity / rank-deficiency validation and positive-SE filtering.
  2. Computes exact Sanderson-Windmeijer conditional F-statistics (F_SW) for each
     exposure k conditioned on all other exposures X_{-k} via iterative
     minimization of Q_{x,k}(delta) (matching WSpiller/MVMR::strength_mvmr),
     flagging conditional weak-instrument bias (F_SW < 10).
  3. Fits Multivariable MR-Egger (with free intercept) to test directional
     horizontal pleiotropy across multiple exposures.
  4. Emits mvmr_direct_effects.tsv, mvmr_conditional_f.tsv, and
     mvmr_forest_diagnostics.png.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2, norm


def safe_invert_normal_eq(mat: np.ndarray, label: str) -> np.ndarray:
    rank = int(np.linalg.matrix_rank(mat))
    cond = float(np.linalg.cond(mat))
    if rank < mat.shape[0] or not np.isfinite(cond) or cond > 1e12:
        print(
            f"ERROR: {label} design matrix is singular or collinear "
            f"(rank={rank}/{mat.shape[0]}, cond={cond:.2e}). "
            "Remove perfectly correlated exposures or provide instruments with distinct effects.",
            file=sys.stderr,
        )
        sys.exit(1)
    return np.linalg.inv(mat)


def fit_mvmr_ivw(X: np.ndarray, y: np.ndarray, se_y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
    """
    Inverse-variance weighted MVMR-IVW (multiplicative random effects):
      theta_hat = (X^T W X)^{-1} X^T W y,  W = diag(1 / se_y^2)
      Q_A = sum_j (y_j - X_j theta_hat)^2 / se_y_j^2  ~ chi2(J - K)
      phi = max(1, Q_A / (J - K))
      Var(theta_hat) = phi * (X^T W X)^{-1}
    """
    J, K = X.shape
    w = 1.0 / (se_y ** 2)
    XtW = X.T * w
    XtWX_inv = safe_invert_normal_eq(XtW @ X, "MVMR-IVW")
    theta = XtWX_inv @ (XtW @ y)
    resid = y - X @ theta
    Q_A = float(np.sum(w * (resid ** 2)))
    df = max(J - K, 1)
    Q_p = float(chi2.sf(Q_A, df=df))
    phi = max(1.0, Q_A / df)
    se = np.sqrt(np.maximum(phi * np.diag(XtWX_inv), 1e-18))
    pval = 2.0 * norm.sf(np.abs(theta / se))
    return theta, se, pval, Q_A, Q_p, phi


def fit_mvmr_egger(X: np.ndarray, y: np.ndarray, se_y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float]:
    """Multivariable MR-Egger (orienting SNPs to positive first exposure, free intercept)."""
    J, K = X.shape
    sign = np.where(X[:, 0] < 0, -1.0, 1.0)
    Xo = X * sign[:, None]
    yo = y * sign
    X_aug = np.column_stack([np.ones(J), Xo])
    w = 1.0 / (se_y ** 2)
    XtW = X_aug.T * w
    XtWX_inv = safe_invert_normal_eq(XtW @ X_aug, "MVMR-Egger")
    coef = XtWX_inv @ (XtW @ yo)
    resid = yo - X_aug @ coef
    Q_E = float(np.sum(w * (resid ** 2)))
    df = max(J - K - 1, 1)
    phi = max(1.0, Q_E / df)
    se_all = np.sqrt(np.maximum(phi * np.diag(XtWX_inv), 1e-18))
    p_all = 2.0 * norm.sf(np.abs(coef / se_all))
    return coef[1:], se_all[1:], p_all[1:], float(coef[0]), float(se_all[0]), float(p_all[0])


def sanderson_windmeijer_cond_f(X: np.ndarray, SE_X: np.ndarray) -> List[Dict[str, float]]:
    """
    Exact Sanderson et al. (2019, 2021) / WSpiller::MVMR::strength_mvmr conditional F_SW:
      Minimize Q_{x,k}(delta) = sum_j (X_{k,j} - X_{-k,j} delta)^2 /
                                (SE_{k,j}^2 + sum_{m != k} delta_m^2 * SE_{m,j}^2)
      over delta via BFGS initialized at 1-step WLS, then F_SW,k = Q_{x,k} / (J - K + 1).
    """
    J, K = X.shape
    results = []
    for k in range(K):
        other = [m for m in range(K) if m != k]
        xk = X[:, k]
        sek = SE_X[:, k]
        X_oth = X[:, other]
        SE_oth = SE_X[:, other]

        wk = 1.0 / (sek ** 2)
        delta0 = np.linalg.lstsq(X_oth * np.sqrt(wk)[:, None], xk * np.sqrt(wk), rcond=None)[0]

        def q_obj(delta: np.ndarray) -> float:
            resid = xk - X_oth @ delta
            var_xk = (sek ** 2) + np.sum((SE_oth ** 2) * (delta[None, :] ** 2), axis=1)
            return float(np.sum((resid ** 2) / np.maximum(var_xk, 1e-18)))

        opt = minimize(q_obj, delta0, method="BFGS")
        Q_xk = float(opt.fun) if (opt.success and np.isfinite(opt.fun)) else q_obj(delta0)
        df = max(J - K + 1, 1)
        F_sw = Q_xk / df
        Q_p = float(chi2.sf(Q_xk, df=df))
        results.append({
            "conditional_F_SW": round(F_sw, 3),
            "Q_xk": round(Q_xk, 3),
            "Q_xk_pval": Q_p,
            "weak_instrument_flag": F_sw < 10.0,
        })
    return results


def make_figure(res_df: pd.DataFrame, f_df: pd.DataFrame, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    ax0 = axes[0]
    ivw = res_df[res_df["method"] == "MVMR-IVW"].reset_index(drop=True)
    egg = res_df[res_df["method"] == "MVMR-Egger"].reset_index(drop=True)
    y_pos = np.arange(len(ivw))

    ax0.errorbar(ivw["beta"], y_pos + 0.14, xerr=1.96 * ivw["se"], fmt="o", color="#2563EB", capsize=3.5, linewidth=1.8, label="MVMR-IVW (direct effect)")
    ax0.errorbar(egg["beta"], y_pos - 0.14, xerr=1.96 * egg["se"], fmt="s", color="#D97706", capsize=3.5, linewidth=1.6, label="MVMR-Egger")
    ax0.axvline(0.0, color="#334155", linestyle="--", linewidth=1.0)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(ivw["exposure"].tolist(), fontsize=9.0)
    ax0.set_xlabel("Direct Causal Effect (Beta ± 95% CI)")
    ax0.set_title("A. Multivariable MR Direct Causal Effects", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8.3, loc="best")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    ax1 = axes[1]
    colors = ["#DC2626" if w else "#16A34A" for w in f_df["weak_instrument_flag"]]
    ax1.barh(np.arange(len(f_df)), f_df["conditional_F_SW"].values, color=colors, alpha=0.82, edgecolor="#1E293B", linewidth=0.6)
    ax1.axvline(10.0, color="#DC2626", linestyle="--", linewidth=1.2, label="Weak-IV threshold (F_SW = 10)")
    ax1.set_yticks(np.arange(len(f_df)))
    ax1.set_yticklabels(f_df["exposure"].tolist(), fontsize=9.0)
    ax1.set_xlabel("Sanderson–Windmeijer Conditional F-statistic")
    ax1.set_title("B. Conditional Instrument Strength (F_SW)", fontweight="bold")
    ax1.legend(frameon=False, fontsize=8.3, loc="lower right")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Multivariable Mendelian Randomization (MVMR-IVW, MVMR-Egger, Sanderson-Windmeijer F_SW)."
    )
    parser.add_argument("--mvmr_input", required=True, help="Harmonized wide TSV/CSV with SNP, beta_out, se_out, and beta_<exp>, se_<exp> columns for each exposure.")
    parser.add_argument("--exposures", required=True, help="Comma-separated list of >=2 exposure names matching beta_<exp> and se_<exp> columns (e.g. LDL,HDL,TG).")
    parser.add_argument("--output_dir", required=True, help="Output directory for MVMR direct effects, conditional F-stats, and diagnostic plot.")
    parser.add_argument("--outcome_binary", nargs="?", const="true", default="false", help="Also report exponentiated Odds Ratios (OR, 95%% CI) for binary outcomes.")
    args = parser.parse_args()
    outcome_binary = str(args.outcome_binary).strip().lower() in {"true", "1", "yes", "y"}

    in_path = Path(args.mvmr_input)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)
    exp_names = [e.strip() for e in args.exposures.split(",") if e.strip()]
    if len(set(exp_names)) != len(exp_names):
        print("ERROR: --exposures contains duplicate exposure names.", file=sys.stderr)
        sys.exit(1)
    if len(exp_names) < 2:
        print("ERROR: --exposures must specify at least 2 unique comma-separated exposures.", file=sys.stderr)
        sys.exit(1)

    se_cols = ["se_out"] + [f"se_{e}" for e in exp_names]
    beta_cols = ["beta_out"] + [f"beta_{e}" for e in exp_names]
    req_cols = beta_cols + se_cols
    missing = [c for c in req_cols if c not in df.columns]
    if missing:
        print(f"ERROR: Missing required columns in mvmr_input: {missing}", file=sys.stderr)
        sys.exit(1)

    sub = df.copy()
    for c in req_cols:
        sub[c] = pd.to_numeric(sub[c], errors="coerce")
    sub = sub.dropna(subset=req_cols)

    # Filter out non-positive standard errors (se <= 0 would inject infinite weights)
    valid_se = np.ones(len(sub), dtype=bool)
    for c in se_cols:
        valid_se &= (sub[c].values > 0) & np.isfinite(sub[c].values)
    n_dropped = int((~valid_se).sum())
    if n_dropped > 0:
        print(f"WARNING: Dropped {n_dropped} SNP row(s) with non-positive or non-finite SE.", file=sys.stderr)
        sub = sub[valid_se].copy()

    J = len(sub)
    K = len(exp_names)
    if J <= K + 1:
        print(f"ERROR: Need at least K+2={K+2} valid harmonized SNPs for MVMR (got {J}).", file=sys.stderr)
        sys.exit(1)

    X = np.column_stack([sub[f"beta_{e}"].values for e in exp_names])
    SE_X = np.column_stack([sub[f"se_{e}"].values for e in exp_names])
    y = sub["beta_out"].values
    se_y = sub["se_out"].values

    b_ivw, se_ivw, p_ivw, Q_A, Q_p, phi = fit_mvmr_ivw(X, y, se_y)
    b_egg, se_egg, p_egg, egg_int, egg_int_se, egg_int_p = fit_mvmr_egger(X, y, se_y)
    f_list = sanderson_windmeijer_cond_f(X, SE_X)

    rows = []
    for method, betas, ses, pvals in [("MVMR-IVW", b_ivw, se_ivw, p_ivw), ("MVMR-Egger", b_egg, se_egg, p_egg)]:
        for i, ename in enumerate(exp_names):
            lo = float(betas[i] - 1.96 * ses[i])
            hi = float(betas[i] + 1.96 * ses[i])
            rec = {
                "method": method,
                "exposure": ename,
                "n_snps": J,
                "beta": round(float(betas[i]), 5),
                "se": round(float(ses[i]), 5),
                "ci95_lo": round(lo, 5),
                "ci95_hi": round(hi, 5),
                "pval": float(pvals[i]),
                "Q_A": round(Q_A, 3) if method == "MVMR-IVW" else np.nan,
                "Q_A_pval": Q_p if method == "MVMR-IVW" else np.nan,
                "egger_intercept": round(egg_int, 5) if method == "MVMR-Egger" else np.nan,
                "egger_intercept_pval": egg_int_p if method == "MVMR-Egger" else np.nan,
            }
            if outcome_binary:
                rec["or"] = round(math.exp(float(np.clip(betas[i], -700.0, 700.0))), 4)
                rec["or_ci95_lo"] = round(math.exp(float(np.clip(lo, -700.0, 700.0))), 4)
                rec["or_ci95_hi"] = round(math.exp(float(np.clip(hi, -700.0, 700.0))), 4)
            rows.append(rec)

    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_dir / "mvmr_direct_effects.tsv", sep="\t", index=False)

    f_df = pd.DataFrame([{"exposure": e, **f} for e, f in zip(exp_names, f_list)])
    f_df.to_csv(out_dir / "mvmr_conditional_f.tsv", sep="\t", index=False)
    make_figure(res_df, f_df, out_dir / "mvmr_forest_diagnostics.png")

    print(f"MVMR complete across {K} exposures ({', '.join(exp_names)}) using {J} SNPs (Q_A={Q_A:.2f}, p={Q_p:.3e}, Egger_int_p={egg_int_p:.3e}).")
    for i, e in enumerate(exp_names):
        print(f"  {e}: IVW beta={b_ivw[i]:.4f} (SE={se_ivw[i]:.4f}, p={p_ivw[i]:.2e}) | F_SW={f_list[i]['conditional_F_SW']:.2f}")


if __name__ == "__main__":
    main()
