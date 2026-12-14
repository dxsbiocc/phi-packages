#!/usr/bin/env python3
"""
Two-Step Mediation Mendelian Randomization (Product-of-Coefficients & Difference Methods).

Implements Burgess et al. (Epidemiology 2017) & Carter et al. (Int. J. Epidemiol. 2021):
  1. Decomposes Total Causal Effect (beta_total: X -> Y) into:
       - Indirect (mediated) effect: beta_ind = beta_xm * beta_my
       - Direct effect:              beta_dir = beta_total - beta_ind
       - Mediation proportion:       PM (%)   = 100 * beta_ind / beta_total
  2. Computes both analytical Delta-method (Sobel + exact Goodman second-order)
     standard errors and parametric Monte Carlo bootstrap 95% CIs (default 10,000 draws).
  3. Flags inconsistent mediation / suppression (sign(beta_ind) != sign(beta_total)
     or PM outside [0%, 100%]) and applies Benjamini-Hochberg FDR across multi-mediator screens.
  4. Emits mr_mediation_results.tsv and mr_mediation_overview.png.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([])
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        adj[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def compute_mediation_row(
    mediator: str,
    b_tot: float, se_tot: float,
    b_xm: float, se_xm: float,
    b_my: float, se_my: float,
    n_boot: int,
    rng: np.random.Generator,
) -> Dict[str, object]:
    b_ind = b_xm * b_my
    b_dir = b_tot - b_ind

    # Analytical Delta-method SEs
    se_ind_sobel = math.sqrt((b_my ** 2) * (se_xm ** 2) + (b_xm ** 2) * (se_my ** 2))
    se_ind_exact = math.sqrt((b_my ** 2) * (se_xm ** 2) + (b_xm ** 2) * (se_my ** 2) + (se_xm ** 2) * (se_my ** 2))
    z_ind = b_ind / max(se_ind_exact, 1e-18)
    p_ind_delta = float(2.0 * norm.sf(abs(z_ind)))

    # Parametric Monte Carlo bootstrap
    draw_xm = rng.normal(b_xm, se_xm, size=n_boot)
    draw_my = rng.normal(b_my, se_my, size=n_boot)
    draw_tot = rng.normal(b_tot, se_tot, size=n_boot)
    draw_ind = draw_xm * draw_my
    draw_dir = draw_tot - draw_ind

    ind_lo, ind_hi = float(np.percentile(draw_ind, 2.5)), float(np.percentile(draw_ind, 97.5))
    dir_lo, dir_hi = float(np.percentile(draw_dir, 2.5)), float(np.percentile(draw_dir, 97.5))
    se_dir_boot = float(np.std(draw_dir, ddof=1))
    p_dir = float(2.0 * norm.sf(abs(b_dir / max(se_dir_boot, 1e-18))))

    # Empirical two-sided bootstrap p-value for indirect effect
    p_ind_boot = float(2.0 * min(np.mean(draw_ind <= 0), np.mean(draw_ind >= 0)))
    p_ind_boot = max(p_ind_boot, 1.0 / (n_boot + 1))

    # Mediation proportion PM (%) — guard near-zero beta_total denominator
    if abs(b_tot) >= 1e-4:
        pm_pct = 100.0 * (b_ind / b_tot)
        # Delta SE for PM = b_ind / b_tot (assuming independent numerator/denominator approximation)
        se_pm_pct = 100.0 * math.sqrt((se_ind_exact / b_tot) ** 2 + ((b_ind * se_tot) / (b_tot ** 2)) ** 2)
        valid_tot = np.abs(draw_tot) >= 1e-4
        if np.any(valid_tot):
            pm_draws = 100.0 * draw_ind[valid_tot] / draw_tot[valid_tot]
            pm_lo, pm_hi = float(np.percentile(pm_draws, 2.5)), float(np.percentile(pm_draws, 97.5))
        else:
            pm_lo, pm_hi = np.nan, np.nan
        suppression = bool((b_ind * b_tot < 0) or (pm_pct < 0.0) or (pm_pct > 100.0))
    else:
        pm_pct = se_pm_pct = pm_lo = pm_hi = np.nan
        suppression = True

    return {
        "mediator": mediator,
        "beta_total": round(b_tot, 5),
        "se_total": round(se_tot, 5),
        "beta_xm": round(b_xm, 5),
        "se_xm": round(se_xm, 5),
        "beta_my": round(b_my, 5),
        "se_my": round(se_my, 5),
        "beta_indirect": round(b_ind, 5),
        "se_indirect_delta": round(se_ind_exact, 5),
        "se_indirect_sobel": round(se_ind_sobel, 5),
        "indirect_ci95_lo_boot": round(ind_lo, 5),
        "indirect_ci95_hi_boot": round(ind_hi, 5),
        "pval_indirect_delta": p_ind_delta,
        "pval_indirect_boot": p_ind_boot,
        "beta_direct": round(b_dir, 5),
        "direct_ci95_lo_boot": round(dir_lo, 5),
        "direct_ci95_hi_boot": round(dir_hi, 5),
        "pval_direct": p_dir,
        "mediation_pct": round(pm_pct, 2) if np.isfinite(pm_pct) else np.nan,
        "mediation_pct_se_delta": round(se_pm_pct, 2) if np.isfinite(se_pm_pct) else np.nan,
        "mediation_pct_ci95_lo_boot": round(pm_lo, 2) if np.isfinite(pm_lo) else np.nan,
        "mediation_pct_ci95_hi_boot": round(pm_hi, 2) if np.isfinite(pm_hi) else np.nan,
        "inconsistent_suppression": suppression,
    }


def make_figure(res_df: pd.DataFrame, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    plot_df = res_df.head(15).iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(plot_df))

    ax0 = axes[0]
    ax0.errorbar(plot_df["beta_total"], y_pos + 0.18, xerr=np.maximum(1.96 * plot_df["se_total"], 0.0), fmt="s", color="#334155", capsize=3, label="Total Effect (X → Y)")
    ax0.errorbar(
        plot_df["beta_direct"], y_pos,
        xerr=[
            np.maximum(plot_df["beta_direct"] - plot_df["direct_ci95_lo_boot"], 0.0),
            np.maximum(plot_df["direct_ci95_hi_boot"] - plot_df["beta_direct"], 0.0),
        ],
        fmt="^", color="#2563EB", capsize=3, label="Direct Effect (Total − Indirect)",
    )
    ax0.errorbar(
        plot_df["beta_indirect"], y_pos - 0.18,
        xerr=[
            np.maximum(plot_df["beta_indirect"] - plot_df["indirect_ci95_lo_boot"], 0.0),
            np.maximum(plot_df["indirect_ci95_hi_boot"] - plot_df["beta_indirect"], 0.0),
        ],
        fmt="o", color="#16A34A", capsize=3, label="Indirect Mediated Effect (X → M → Y)",
    )
    ax0.axvline(0.0, color="#94A3B8", linestyle="--", linewidth=1.0)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(plot_df["mediator"].tolist(), fontsize=8.6)
    ax0.set_xlabel("Causal Effect Size (Beta ± 95% CI)")
    ax0.set_title("A. Total, Direct & Indirect Effect Decomposition", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8.0, loc="best")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    ax1 = axes[1]
    raw_pm = plot_df["mediation_pct"].values.astype(float)
    pm_plot = np.where(np.isfinite(raw_pm), np.clip(raw_pm, -200.0, 200.0), 0.0)
    colors = ["#D97706" if s else "#0D9488" for s in plot_df["inconsistent_suppression"]]
    ax1.barh(y_pos, pm_plot, color=colors, alpha=0.84, edgecolor="#1E293B", linewidth=0.6)
    for yi, rv, pv in zip(y_pos, raw_pm, pm_plot):
        if not np.isfinite(rv):
            ax1.text(2.0, yi, "N/A (|Total|<1e-4)", va="center", ha="left", fontsize=7.5, color="#64748B")
        elif abs(rv) > 200.0:
            ha = "right" if rv > 0 else "left"
            offset = -4.0 if rv > 0 else 4.0
            ax1.text(pv + offset, yi, f"{rv:.0f}% (clipped)", va="center", ha=ha, fontsize=7.5, color="#FFFFFF", fontweight="bold")
    ax1.axvline(0.0, color="#334155", linewidth=1.0)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(plot_df["mediator"].tolist(), fontsize=8.6)
    ax1.set_xlabel("Mediation Proportion (%)")
    ax1.set_title("B. Proportion Mediated (Orange = Suppression / Out of [0,100]%)", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Two-Step Mediation Mendelian Randomization (Burgess 2017; Carter 2021)."
    )
    parser.add_argument("--output_dir", required=True, help="Output directory for mediation results table and overview plot.")
    parser.add_argument("--mediation_table", default=None, help="Optional TSV/CSV with mediator, beta_total, se_total, beta_xm, se_xm, beta_my, se_my for batch screening.")
    parser.add_argument("--mediator_name", default="Mediator", help="Mediator label for single-mediator CLI mode (default: Mediator).")
    parser.add_argument("--beta_total", type=float, default=None, help="Total MR causal effect of exposure on outcome (X -> Y).")
    parser.add_argument("--se_total", type=float, default=None, help="Standard error of beta_total (> 0).")
    parser.add_argument("--beta_xm", type=float, default=None, help="Step-1 MR effect of exposure on mediator (X -> M).")
    parser.add_argument("--se_xm", type=float, default=None, help="Standard error of beta_xm (> 0).")
    parser.add_argument("--beta_my", type=float, default=None, help="Step-2 MR/MVMR direct effect of mediator on outcome (M -> Y | X).")
    parser.add_argument("--se_my", type=float, default=None, help="Standard error of beta_my (> 0).")
    parser.add_argument("--n_boot", type=int, default=10000, help="Parametric Monte Carlo bootstrap draws for 95%% CIs (default: 10000).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for bootstrap reproducibility (default: 42).")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    n_boot = max(int(args.n_boot), 500)

    records = []
    if args.mediation_table:
        in_path = Path(args.mediation_table)
        sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
        df = pd.read_csv(in_path, sep=sep)
        m_c = pick_col(df, ["mediator", "mediator_name", "trait", "protein", "metabolite"])
        req = ["beta_total", "se_total", "beta_xm", "se_xm", "beta_my", "se_my"]
        missing = [c for c in req if c not in df.columns]
        if missing:
            print(f"ERROR: Missing required columns in mediation_table: {missing}", file=sys.stderr)
            sys.exit(1)
        num_df = df[req].apply(pd.to_numeric, errors="coerce")
        for i in range(len(df)):
            vals = [float(num_df.iloc[i][c]) for c in req]
            if not all(np.isfinite(vals)) or vals[1] <= 0 or vals[3] <= 0 or vals[5] <= 0:
                print(f"WARNING: Skipped row {i} with non-positive SE or non-finite/non-numeric beta.", file=sys.stderr)
                continue
            mname = str(df.iloc[i][m_c]).strip() if m_c else f"Mediator_{i+1}"
            records.append(compute_mediation_row(mname, *vals, n_boot=n_boot, rng=rng))
    else:
        params = [args.beta_total, args.se_total, args.beta_xm, args.se_xm, args.beta_my, args.se_my]
        if any(v is None for v in params):
            print("ERROR: Provide either --mediation_table or all 6 scalar parameters (--beta_total, --se_total, --beta_xm, --se_xm, --beta_my, --se_my).", file=sys.stderr)
            sys.exit(1)
        if args.se_total <= 0 or args.se_xm <= 0 or args.se_my <= 0:
            print("ERROR: All standard errors (--se_total, --se_xm, --se_my) must be > 0.", file=sys.stderr)
            sys.exit(1)
        records.append(compute_mediation_row(args.mediator_name, *params, n_boot=n_boot, rng=rng))

    res_df = pd.DataFrame(records)
    if res_df.empty:
        print("ERROR: No valid mediation records to analyze.", file=sys.stderr)
        sys.exit(1)

    res_df["fdr_indirect_delta"] = bh_fdr(res_df["pval_indirect_delta"].values)
    res_df = res_df.sort_values("pval_indirect_delta", ascending=True).reset_index(drop=True)
    res_df.to_csv(out_dir / "mr_mediation_results.tsv", sep="\t", index=False)
    make_figure(res_df, out_dir / "mr_mediation_overview.png")

    print(f"Two-Step Mediation MR complete across {len(res_df)} mediator(s) ({n_boot} bootstrap draws).")
    for _, r in res_df.head(5).iterrows():
        pm_s = f"{r['mediation_pct']:.1f}%" if pd.notna(r["mediation_pct"]) else "N/A"
        print(f"  {r['mediator']}: Total={r['beta_total']:.4f}, Indirect={r['beta_indirect']:.4f} (p={r['pval_indirect_delta']:.2e}), PM={pm_s}")


if __name__ == "__main__":
    main()
