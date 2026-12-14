#!/usr/bin/env python3
"""
Microbial & Cell Growth Curve Kinetics (Zwietering 1990 Gompertz & Logistic).

Implements Zwietering et al. (Appl. Environ. Microbiol. 1990) & growthcurver/AMiGA:
  1. Aggregates duplicate timestamps and flags non-growing/flat cultures (NO_GROWTH).
  2. Fits both Modified Gompertz:
       y(t) = y0 + A * exp(-exp((mu_max * e / A) * (lag - t) + 1))
     and Logistic:
       y(t) = y0 + A / (1 + exp((4 * mu_max / A) * (lag - t) + 2))
     via nonlinear least-squares (scipy.optimize.curve_fit), supporting negative
     blank-subtracted baselines and selecting the best model per curve by AICc.
  3. Extracts lag phase (lambda), Zwietering maximum absolute slope (mu_max),
     inflection-point specific growth rate (r_spec = mu_max / y(t_inf) in 1/time),
     dimensionally exact doubling time (t_d = ln(2) / r_spec), carrying capacity (A),
     and empirical trapezoidal AUC.
  4. Summarizes replicates per condition with Welch's t-test vs control.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import ttest_ind


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def gompertz_zwietering(t: np.ndarray, y0: float, A: float, mu: float, lag: float) -> np.ndarray:
    A_s = max(A, 1e-6)
    z = np.clip((mu * math.e / A_s) * (lag - t) + 1.0, -50.0, 50.0)
    return y0 + A_s * np.exp(-np.exp(z))


def logistic_zwietering(t: np.ndarray, y0: float, A: float, mu: float, lag: float) -> np.ndarray:
    A_s = max(A, 1e-6)
    z = np.clip((4.0 * mu / A_s) * (lag - t) + 2.0, -50.0, 50.0)
    return y0 + A_s / (1.0 + np.exp(z))


def calc_aicc(rss: float, n: int, k: int = 4) -> float:
    rss_c = max(rss, 1e-12)
    aic = n * math.log(rss_c / n) + 2 * k
    if n - k - 1 > 0:
        return aic + (2 * k * (k + 1)) / (n - k - 1)
    return aic


def fit_growth_curve(t_raw: np.ndarray, y_raw: np.ndarray) -> Dict[str, object]:
    # Aggregate duplicate timestamps
    agg = pd.DataFrame({"t": t_raw, "y": y_raw}).groupby("t", as_index=False)["y"].mean().sort_values("t")
    t = agg["t"].values.astype(float)
    y = agg["y"].values.astype(float)
    n = len(t)

    y0_init = float(np.min(y[: max(3, n // 5)]))
    y_max = float(np.max(y))
    A_raw = y_max - y0_init
    auc_emp = float(np.trapezoid(np.maximum(y - y0_init, 0.0), t)) if hasattr(np, "trapezoid") else float(np.trapz(np.maximum(y - y0_init, 0.0), t))

    # Flat / dead culture guard
    if n < 6 or not np.isfinite(A_raw) or A_raw < 1e-4 or float(np.std(y)) < 1e-5:
        return {
            "best_model": "NO_GROWTH",
            "y0": round(y0_init, 4),
            "carrying_capacity_A": round(max(A_raw, 0.0), 4),
            "mu_max": 0.0,
            "specific_growth_rate": 0.0,
            "doubling_time": np.nan,
            "lag_time": np.nan,
            "auc_empirical": round(auc_emp, 4),
            "r2": np.nan,
            "_t": t, "_y": y, "_pred": np.full_like(y, float(np.mean(y))),
        }

    A_init = max(A_raw, 1e-3)
    dt = np.diff(t)
    dy = np.diff(y)
    slopes = np.where(dt > 0, dy / np.maximum(dt, 1e-9), 0.0)
    mu_init = max(float(np.max(slopes)), 1e-4)
    max_idx = int(np.argmax(slopes))
    lag_init = float(np.clip(t[max_idx] - (y[max_idx] - y0_init) / max(mu_init, 1e-4), 0.0, max(float(t.max()) - 1e-3, 0.0)))

    # Allow negative blank-subtracted baselines while guaranteeing p0 is strictly inside bounds
    y0_lo = min(y0_init - abs(A_init) - 0.5, -1.0)
    y0_hi = y_max + 1.0
    A_hi = max(A_init * 4.0, abs(y_max) * 3.0) + 1.0
    mu_hi = mu_init * 10.0 + 1.0
    t_hi = max(float(t.max()), 1e-3)

    p0 = [
        float(np.clip(y0_init, y0_lo + 1e-5, y0_hi - 1e-5)),
        float(np.clip(A_init, 1e-4, A_hi - 1e-5)),
        float(np.clip(mu_init, 1e-5, mu_hi - 1e-5)),
        float(np.clip(lag_init, 0.0, t_hi - 1e-5)),
    ]
    bounds = ([y0_lo, 1e-5, 1e-6, 0.0], [y0_hi, A_hi, mu_hi, t_hi])

    ss_tot = float(np.sum((y - y.mean()) ** 2))
    fits: List[Tuple[str, float, np.ndarray, float, np.ndarray]] = []
    for name, fn in [("Gompertz", gompertz_zwietering), ("Logistic", logistic_zwietering)]:
        try:
            popt, _ = curve_fit(fn, t, y, p0=p0, bounds=bounds, maxfev=15000)
            pred = fn(t, *popt)
            rss = float(np.sum((y - pred) ** 2))
            r2 = 1.0 - rss / max(ss_tot, 1e-12)
            aicc = calc_aicc(rss, n, k=4)
            fits.append((name, aicc, popt, r2, pred))
        except Exception:
            continue

    if not fits:
        y_inf_emp = max(y0_init + A_init / math.e, 1e-3)
        r_spec = mu_init / y_inf_emp
        return {
            "best_model": "EMPIRICAL_ONLY",
            "y0": round(y0_init, 4),
            "carrying_capacity_A": round(A_init, 4),
            "mu_max": round(mu_init, 4),
            "specific_growth_rate": round(r_spec, 4),
            "doubling_time": round(math.log(2.0) / max(r_spec, 1e-6), 4),
            "lag_time": round(lag_init, 4),
            "auc_empirical": round(auc_emp, 4),
            "r2": np.nan,
            "_t": t, "_y": y, "_pred": y,
        }

    fits.sort(key=lambda x: x[1])
    best_name, _, popt, r2, pred = fits[0]
    y0, A, mu, lag = [float(v) for v in popt]
    # Inflection-point biomass for dimensionally exact specific growth rate r_spec (1/time)
    y_inf = (y0 + A / math.e) if best_name == "Gompertz" else (y0 + A / 2.0)
    y_inf_pos = max(y_inf, A / math.e, 1e-3)
    r_spec = mu / y_inf_pos
    td = math.log(2.0) / max(r_spec, 1e-6)
    return {
        "best_model": best_name,
        "y0": round(y0, 4),
        "carrying_capacity_A": round(A, 4),
        "mu_max": round(mu, 4),
        "specific_growth_rate": round(r_spec, 4),
        "doubling_time": round(td, 4),
        "lag_time": round(lag, 4),
        "auc_empirical": round(auc_emp, 4),
        "r2": round(r2, 4),
        "_t": t, "_y": y, "_pred": pred,
    }


def make_figure(
    traces: List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]],
    cond_df: pd.DataFrame,
    time_unit: str,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.0), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    ax0 = axes[0]
    cmap = plt.get_cmap("tab10")
    conds = cond_df["condition"].tolist()
    by_cond: Dict[str, List[Tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    for c, t, y, pred in traces:
        by_cond.setdefault(c, []).append((t, y, pred))

    for i, c in enumerate(conds[:10]):
        col = cmap(i % 10)
        curves = by_cond.get(c, [])
        if not curves:
            continue
        t0 = curves[0][0]
        ys = np.array([np.interp(t0, t, y) for t, y, _ in curves])
        ps = np.array([np.interp(t0, t, p) for t, _, p in curves])
        ax0.plot(t0, ps.mean(axis=0), color=col, linewidth=2.0, label=c)
        ax0.scatter(t0, ys.mean(axis=0), color=col, s=16, alpha=0.65)
        if len(curves) > 1:
            sd = ys.std(axis=0, ddof=1)
            ax0.fill_between(t0, ys.mean(axis=0) - sd, ys.mean(axis=0) + sd, color=col, alpha=0.15)
    ax0.set_xlabel(f"Time ({time_unit})")
    ax0.set_ylabel("Growth Signal (OD600 / Biomass)")
    ax0.set_title("A. Fitted Growth Kinetics (Mean ± SD)", fontweight="bold")
    if conds:
        ax0.legend(frameon=False, fontsize=8.3, loc="upper left")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    ax1 = axes[1]
    plot_df = cond_df.sort_values("mean_mu_max", ascending=True)
    y_pos = np.arange(len(plot_df))
    ax1.barh(y_pos, plot_df["mean_mu_max"].values, xerr=plot_df["sd_mu_max"].fillna(0.0).values, color="#2563EB", alpha=0.82, edgecolor="#1E293B", linewidth=0.6, capsize=3)
    ax1.set_yticks(y_pos)
    labels = [
        f"{r['condition']} (lag={r['mean_lag']:.1f}{time_unit})" if pd.notna(r["mean_lag"]) else f"{r['condition']} (no growth)"
        for _, r in plot_df.iterrows()
    ]
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.set_xlabel(f"Maximum Growth Rate μ_max (signal / {time_unit})")
    ax1.set_title("B. Growth Rate Comparison (μ_max ± SD)", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Microbial & Cell Growth Curve Kinetics (Zwietering 1990 Gompertz/Logistic)."
    )
    parser.add_argument("--growth_data", required=True, help="Long-format TSV/CSV with time, signal/od600, condition, and optional replicate/well.")
    parser.add_argument("--output_dir", required=True, help="Output directory for curve fits, condition summary, and figure.")
    parser.add_argument("--control_condition", default=None, help="Optional control condition name for Welch t-test on mu_max and AUC.")
    parser.add_argument("--time_unit", default="h", help="Time unit label for plots (default: h).")
    args = parser.parse_args()

    in_path = Path(args.growth_data)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)
    t_col = pick_col(df, ["time", "time_h", "hours", "t"])
    y_col = pick_col(df, ["od600", "od", "signal", "confluence", "absorbance", "value", "y"])
    c_col = pick_col(df, ["condition", "strain", "treatment", "sample", "group"])
    r_col = pick_col(df, ["replicate", "well", "rep"])

    if not (t_col and y_col):
        print("ERROR: Input must contain time and od600/signal columns.", file=sys.stderr)
        sys.exit(1)

    df = df.copy()
    df["t"] = pd.to_numeric(df[t_col], errors="coerce")
    df["y"] = pd.to_numeric(df[y_col], errors="coerce")
    df = df.dropna(subset=["t", "y"])
    df["condition"] = df[c_col].astype(str).str.strip() if c_col else "Sample"
    df["replicate"] = df[r_col].astype(str).str.strip() if r_col else "Rep1"

    fit_rows = []
    traces = []
    for (cond, rep), grp in df.groupby(["condition", "replicate"]):
        if len(grp) < 6:
            continue
        res = fit_growth_curve(grp["t"].values, grp["y"].values)
        traces.append((cond, res.pop("_t"), res.pop("_y"), res.pop("_pred")))
        fit_rows.append({"condition": cond, "replicate": rep, **res})

    fit_df = pd.DataFrame(fit_rows)
    if fit_df.empty:
        print("ERROR: No growth curves with >=6 timepoints found.", file=sys.stderr)
        sys.exit(1)
    fit_df.to_csv(out_dir / "growth_curve_fits.tsv", sep="\t", index=False)

    ctrl = args.control_condition
    if ctrl is not None and ctrl not in set(fit_df["condition"].unique()):
        print(f"WARNING: --control_condition '{ctrl}' not found in data; Welch p-values will be NaN.", file=sys.stderr)
    ctrl_mu = fit_df.loc[fit_df["condition"] == ctrl, "mu_max"].dropna().values if ctrl else np.array([])
    cond_rows = []
    for cond, grp in fit_df.groupby("condition"):
        mus = grp["mu_max"].dropna().values
        pval = np.nan
        if ctrl and cond != ctrl and len(mus) >= 2 and len(ctrl_mu) >= 2:
            _, pval = ttest_ind(mus, ctrl_mu, equal_var=False)
        cond_rows.append({
            "condition": cond,
            "n_reps": len(grp),
            "dominant_model": grp["best_model"].mode().iloc[0],
            "mean_mu_max": round(float(np.mean(mus)), 4) if len(mus) else np.nan,
            "sd_mu_max": round(float(np.std(mus, ddof=1)), 4) if len(mus) > 1 else 0.0,
            "mean_specific_growth_rate": round(float(grp["specific_growth_rate"].mean()), 4) if grp["specific_growth_rate"].notna().any() else np.nan,
            "mean_doubling_time": round(float(grp["doubling_time"].mean()), 4) if grp["doubling_time"].notna().any() else np.nan,
            "mean_lag": round(float(grp["lag_time"].mean()), 4) if grp["lag_time"].notna().any() else np.nan,
            "mean_carrying_capacity": round(float(grp["carrying_capacity_A"].mean()), 4),
            "mean_auc": round(float(grp["auc_empirical"].mean()), 4),
            "mean_r2": round(float(grp["r2"].mean()), 4) if grp["r2"].notna().any() else np.nan,
            "welch_pval_mu_vs_ctrl": float(pval) if np.isfinite(pval) else np.nan,
        })
    cond_df = pd.DataFrame(cond_rows).sort_values("mean_mu_max", ascending=False).reset_index(drop=True)
    cond_df.to_csv(out_dir / "growth_condition_summary.tsv", sep="\t", index=False)
    make_figure(traces, cond_df, args.time_unit, out_dir / "growth_kinetics_overview.png")

    print(f"Fitted {len(fit_df)} growth curves across {len(cond_df)} conditions.")
    top = cond_df.iloc[0]
    lag_s = f"{top['mean_lag']:.2f}{args.time_unit}" if pd.notna(top["mean_lag"]) else "N/A"
    r2_s = f"{top['mean_r2']:.3f}" if pd.notna(top["mean_r2"]) else "N/A"
    print(f"Fastest growth: {top['condition']} (mu_max={top['mean_mu_max']:.3f}, lag={lag_s}, R²={r2_s})")


if __name__ == "__main__":
    main()
