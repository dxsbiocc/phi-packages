#!/usr/bin/env python3
"""
Differential Scanning Fluorimetry (DSF / nanoDSF) Thermal Shift Assay Analysis.

Implements Niesen et al. (Nature Protocols 2007) & DSFworld (Wu et al.,
gestwicki-lab/dsfworld):
  1. Aggregates duplicate temperature points and computes Savitzky-Golay
     smoothed fluorescence derivative (dF/dT) melting temperature (Tm_deriv),
     supporting both standard increasing (SYPRO Orange) and inverted/decreasing
     (nanoDSF 350/330 ratio) unfolding transitions while flagging flat/dead
     wells (NO_TRANSITION).
  2. Nonlinear least-squares Boltzmann two-state unfolding fit on the
     pre-peak transition window (trimming post-peak dye quenching decay):
       F(T) = (yN + mN * T) + ((yU + mU * T) - (yN + mN * T)) / (1 + exp((Tm - T) / k))
  3. Replicate summarization, ligand-vs-control thermal shift (delta_Tm),
     and two-sided Welch's t-test.
  4. Emits dsf_curve_fits.tsv, dsf_condition_summary.tsv, and
     dsf_thermal_shift_overview.png.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter
from scipy.stats import ttest_ind


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def boltzmann_two_state(T: np.ndarray, yN: float, mN: float, yU: float, mU: float, Tm: float, k: float) -> np.ndarray:
    z = np.clip((Tm - T) / max(k, 1e-3), -60.0, 60.0)
    return (yN + mN * T) + ((yU + mU * T) - (yN + mN * T)) / (1.0 + np.exp(z))


def fit_single_dsf_curve(T_raw: np.ndarray, F_raw: np.ndarray) -> Dict[str, object]:
    # Aggregate duplicate temperature points to prevent dt=0 in np.gradient
    agg = pd.DataFrame({"T": T_raw, "F": F_raw}).groupby("T", as_index=False)["F"].mean().sort_values("T")
    T = agg["T"].values.astype(float)
    F = agg["F"].values.astype(float)
    n = len(T)

    if n < 6:
        return {
            "tm_deriv_c": np.nan, "tm_boltzmann_c": np.nan, "tm_boltzmann_se_c": np.nan,
            "boltzmann_slope_k": np.nan, "boltzmann_r2": np.nan, "tm_best_c": np.nan,
            "max_df_dt": np.nan, "direction": "NONE", "boltzmann_fit_ok": False,
            "qc_flag": "TOO_FEW_UNIQUE_TEMPS",
            "_T": T, "_F_smooth": F, "_dF_dT": np.zeros_like(F),
        }

    # 1. Savitzky-Golay smoothing & first derivative
    win = min(n if n % 2 == 1 else n - 1, 11)
    F_smooth = savgol_filter(F, window_length=win, polyorder=2) if win >= 5 else F.copy()
    dF_dT = np.gradient(F_smooth, T)

    f_range = float(np.max(F_smooth) - np.min(F_smooth))
    if not np.isfinite(f_range) or f_range < 1e-9 or float(np.std(F_smooth)) < 1e-9:
        return {
            "tm_deriv_c": np.nan, "tm_boltzmann_c": np.nan, "tm_boltzmann_se_c": np.nan,
            "boltzmann_slope_k": np.nan, "boltzmann_r2": np.nan, "tm_best_c": np.nan,
            "max_df_dt": 0.0, "direction": "FLAT", "boltzmann_fit_ok": False,
            "qc_flag": "NO_TRANSITION",
            "_T": T, "_F_smooth": F_smooth, "_dF_dT": dF_dT,
        }

    # Detect increasing (SYPRO Orange) vs inverted/decreasing (nanoDSF 350/330 drop)
    pos_peak = float(np.max(dF_dT))
    neg_peak = float(np.max(-dF_dT))
    inverted = (neg_peak > pos_peak * 1.15) and (float(F_smooth[-1]) < float(F_smooth[0]))
    F_work = -F_smooth if inverted else F_smooth
    F_raw_work = -F if inverted else F
    dF_work = -dF_dT if inverted else dF_dT

    # Peak fluorescence index (post-peak decay excluded per Niesen 2007)
    peak_idx = int(np.argmax(F_work))
    search_end = max(peak_idx + 1, min(n, 4))
    deriv_idx = int(np.argmax(dF_work[:search_end]))
    tm_deriv = float(T[deriv_idx])
    max_dfdt = float(dF_dT[deriv_idx])

    # 2. Boltzmann two-state fit on transition window [min_before_peak .. peak_idx + 2]
    pre_min_idx = int(np.argmin(F_work[: max(deriv_idx + 1, 1)]))
    fit_start = max(0, pre_min_idx - 2)
    fit_end = min(n, peak_idx + 2)
    T_fit = T[fit_start:fit_end]
    F_fit = F_raw_work[fit_start:fit_end]

    tm_boltz = np.nan
    tm_se = np.nan
    slope_k = np.nan
    r2_boltz = np.nan
    fit_ok = False
    ss_tot = float(np.sum((F_fit - F_fit.mean()) ** 2)) if len(F_fit) > 0 else 0.0

    if len(T_fit) >= 7 and ss_tot > 1e-12:
        t_lo, t_hi = float(T_fit.min()), float(T_fit.max())
        tm_init = float(np.clip(tm_deriv, t_lo + 1e-3, t_hi - 1e-3))
        yN0 = float(np.percentile(F_fit[: max(3, len(F_fit) // 4)], 20))
        yU0 = float(np.max(F_fit))
        p0 = [yN0, 0.0, yU0, 0.0, tm_init, 2.0]
        bounds = (
            [-np.inf, -np.inf, -np.inf, -np.inf, t_lo, 0.2],
            [np.inf, np.inf, np.inf, np.inf, t_hi, 15.0],
        )
        try:
            popt, pcov = curve_fit(boltzmann_two_state, T_fit, F_fit, p0=p0, bounds=bounds, maxfev=15000)
            pred = boltzmann_two_state(T_fit, *popt)
            ss_res = float(np.sum((F_fit - pred) ** 2))
            r2_boltz = 1.0 - ss_res / ss_tot
            tm_boltz = float(popt[4])
            slope_k = float(popt[5])
            if np.isfinite(pcov[4, 4]) and pcov[4, 4] >= 0:
                tm_se = float(np.sqrt(pcov[4, 4]))
            fit_ok = bool(np.isfinite(r2_boltz) and r2_boltz >= 0.85)
        except Exception:
            fit_ok = False

    tm_best = tm_boltz if (fit_ok and np.isfinite(tm_boltz)) else tm_deriv
    return {
        "tm_deriv_c": round(tm_deriv, 3),
        "tm_boltzmann_c": round(tm_boltz, 3) if np.isfinite(tm_boltz) else np.nan,
        "tm_boltzmann_se_c": round(tm_se, 4) if np.isfinite(tm_se) else np.nan,
        "boltzmann_slope_k": round(slope_k, 3) if np.isfinite(slope_k) else np.nan,
        "boltzmann_r2": round(r2_boltz, 4) if np.isfinite(r2_boltz) else np.nan,
        "tm_best_c": round(tm_best, 3),
        "max_df_dt": round(max_dfdt, 4),
        "direction": "INVERTED" if inverted else "STANDARD",
        "boltzmann_fit_ok": fit_ok,
        "qc_flag": "OK" if fit_ok else "DERIV_FALLBACK",
        "_T": T,
        "_F_smooth": F_smooth,
        "_dF_dT": dF_dT,
    }


def make_figure(
    traces: List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]],
    cond_df: pd.DataFrame,
    control_name: Optional[str],
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.0), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    ax0 = axes[0]
    cmap = plt.get_cmap("tab10")
    cond_list = cond_df["condition"].tolist()
    color_map = {c: cmap(i % 10) for i, c in enumerate(cond_list)}

    by_cond: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {}
    for cond, T, F_sm, dF in traces:
        by_cond.setdefault(cond, []).append((T, dF))

    for cond in cond_list[:10]:
        curves = by_cond.get(cond, [])
        if not curves:
            continue
        T0 = curves[0][0]
        mean_df = np.mean([np.interp(T0, t, df) for t, df in curves], axis=0)
        lw = 2.2 if cond == control_name else 1.7
        ls = "--" if cond == control_name else "-"
        ax0.plot(T0, mean_df, color=color_map[cond], linewidth=lw, linestyle=ls, label=cond)

    ax0.set_xlabel("Temperature (°C)")
    ax0.set_ylabel("First Derivative dF/dT (RFU / °C)")
    ax0.set_title("A. DSF Melting Derivative Profiles (dF/dT)", fontweight="bold")
    if cond_list:
        ax0.legend(frameon=False, fontsize=8.2, loc="best")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    ax1 = axes[1]
    plot_df = cond_df.dropna(subset=["mean_tm_c"]).sort_values("mean_tm_c", ascending=True)
    y_pos = np.arange(len(plot_df))
    if len(plot_df) > 0:
        if control_name and plot_df["delta_tm_c"].notna().any():
            vals = plot_df["delta_tm_c"].values
            errs = plot_df["sd_tm_c"].fillna(0.0).values
            colors = ["#64748B" if c == control_name else ("#16A34A" if v >= 0 else "#DC2626") for c, v in zip(plot_df["condition"], vals)]
            ax1.barh(y_pos, vals, xerr=errs, color=colors, alpha=0.84, edgecolor="#1E293B", linewidth=0.6, capsize=3)
            ax1.axvline(0.0, color="#334155", linewidth=1.0)
            ax1.set_xlabel(f"Thermal Shift ΔTm vs {control_name} (°C)")
            ax1.set_title("B. Ligand-Induced Thermal Stabilization (ΔTm ± SD)", fontweight="bold")
        else:
            vals = plot_df["mean_tm_c"].values
            errs = plot_df["sd_tm_c"].fillna(0.0).values
            ax1.barh(y_pos, vals, xerr=errs, color="#2563EB", alpha=0.82, edgecolor="#1E293B", linewidth=0.6, capsize=3)
            ax1.set_xlabel("Melting Temperature Tm (°C)")
            ax1.set_title("B. Melting Temperature by Condition (Tm ± SD)", fontweight="bold")
        ax1.set_yticks(y_pos)
        ax1.set_yticklabels([f"{r['condition']} (n={int(r['n_valid_reps'])})" for _, r in plot_df.iterrows()], fontsize=8.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="DSF / nanoDSF Thermal Shift Assay Analysis (Niesen 2007 Boltzmann + dF/dT)."
    )
    parser.add_argument("--melt_data", required=True, help="Long-format DSF TSV/CSV with temperature, fluorescence, condition, and optional replicate/well.")
    parser.add_argument("--output_dir", required=True, help="Output directory for curve fits, condition summary, and figure.")
    parser.add_argument("--control_condition", default=None, help="Control/vehicle condition name (e.g. DMSO or Buffer) for delta_Tm and Welch t-test.")
    parser.add_argument("--temp_min", type=float, default=None, help="Optional minimum temperature cutoff (°C).")
    parser.add_argument("--temp_max", type=float, default=None, help="Optional maximum temperature cutoff (°C).")
    args = parser.parse_args()

    in_path = Path(args.melt_data)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)
    t_col = pick_col(df, ["temperature", "temp", "temp_c", "t"])
    f_col = pick_col(df, ["fluorescence", "rfu", "signal", "ratio_350_330", "f"])
    c_col = pick_col(df, ["condition", "ligand", "sample", "treatment", "group"])
    r_col = pick_col(df, ["replicate", "well", "rep", "curve_id"])

    if not (t_col and f_col):
        print("ERROR: Input must contain temperature and fluorescence/rfu/signal columns.", file=sys.stderr)
        sys.exit(1)

    df = df.copy()
    df["T"] = pd.to_numeric(df[t_col], errors="coerce")
    df["F"] = pd.to_numeric(df[f_col], errors="coerce")
    df = df.dropna(subset=["T", "F"])
    if args.temp_min is not None:
        df = df[df["T"] >= args.temp_min]
    if args.temp_max is not None:
        df = df[df["T"] <= args.temp_max]

    df["condition"] = df[c_col].astype(str).str.strip() if c_col else "Sample"
    df["replicate"] = df[r_col].astype(str).str.strip() if r_col else "Rep1"

    fit_rows = []
    traces = []
    for (cond, rep), grp in df.groupby(["condition", "replicate"]):
        if len(grp) < 6:
            continue
        res = fit_single_dsf_curve(grp["T"].values, grp["F"].values)
        traces.append((cond, res.pop("_T"), res.pop("_F_smooth"), res.pop("_dF_dT")))
        fit_rows.append({"condition": cond, "replicate": rep, **res})

    fit_df = pd.DataFrame(fit_rows)
    if fit_df.empty:
        print("ERROR: No valid DSF melt curves with >=6 temperature points.", file=sys.stderr)
        sys.exit(1)
    fit_df.to_csv(out_dir / "dsf_curve_fits.tsv", sep="\t", index=False)

    ctrl = args.control_condition
    if ctrl is not None and ctrl not in set(fit_df["condition"].unique()):
        print(f"WARNING: --control_condition '{ctrl}' not found in data; delta_Tm will be NaN.", file=sys.stderr)
    elif ctrl is None:
        for cand in fit_df["condition"].unique():
            if cand.lower() in {"dmso", "buffer", "vehicle", "control", "apo", "wt"}:
                ctrl = cand
                break

    ctrl_vals = fit_df.loc[fit_df["condition"] == ctrl, "tm_best_c"].dropna().values if ctrl else np.array([])
    ctrl_mean = float(np.mean(ctrl_vals)) if len(ctrl_vals) > 0 else np.nan

    cond_rows = []
    for cond, grp in fit_df.groupby("condition"):
        vals = grp["tm_best_c"].dropna().values
        m_tm = float(np.mean(vals)) if len(vals) > 0 else np.nan
        s_tm = float(np.std(vals, ddof=1)) if len(vals) > 1 else (0.0 if len(vals) == 1 else np.nan)
        dtm = (m_tm - ctrl_mean) if (np.isfinite(m_tm) and np.isfinite(ctrl_mean)) else np.nan
        pval = np.nan
        if ctrl and cond != ctrl and len(vals) >= 2 and len(ctrl_vals) >= 2:
            _, pval = ttest_ind(vals, ctrl_vals, equal_var=False)
        cond_rows.append({
            "condition": cond,
            "n_reps": len(grp),
            "n_valid_reps": len(vals),
            "mean_tm_c": round(m_tm, 3) if np.isfinite(m_tm) else np.nan,
            "sd_tm_c": round(s_tm, 3) if np.isfinite(s_tm) else np.nan,
            "delta_tm_c": round(dtm, 3) if np.isfinite(dtm) else np.nan,
            "welch_pval": float(pval) if np.isfinite(pval) else np.nan,
            "mean_boltzmann_r2": round(float(grp["boltzmann_r2"].mean()), 4) if grp["boltzmann_r2"].notna().any() else np.nan,
        })
    cond_df = pd.DataFrame(cond_rows).sort_values("mean_tm_c", ascending=False, na_position="last").reset_index(drop=True)
    cond_df.to_csv(out_dir / "dsf_condition_summary.tsv", sep="\t", index=False)
    make_figure(traces, cond_df, ctrl, out_dir / "dsf_thermal_shift_overview.png")

    print(f"Fitted {len(fit_df)} DSF curves across {len(cond_df)} conditions (control={ctrl or 'none'}).")
    valid_conds = cond_df.dropna(subset=["mean_tm_c"])
    if not valid_conds.empty:
        top = valid_conds.iloc[0]
        print(f"Highest Tm: {top['condition']} = {top['mean_tm_c']:.2f} ± {top['sd_tm_c']:.2f} °C" + (f" (ΔTm={top['delta_tm_c']:+.2f} °C)" if pd.notna(top["delta_tm_c"]) else ""))


if __name__ == "__main__":
    main()
