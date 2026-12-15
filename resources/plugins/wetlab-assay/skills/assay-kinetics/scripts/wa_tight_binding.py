#!/usr/bin/env python3
"""
Morrison Tight-Binding Enzyme Inhibition & 1-Site vs 2-Site Saturation Binding.

Implements Morrison (Biochim. Biophys. Acta 1969), Copeland (2nd ed.), and
Hulme & Trevethick (Br. J. Pharmacol. 2010):
  - Mode `morrison`:
      Fits the exact Morrison quadratic equation for tight-binding inhibitors
      (where [E]_t approaches or exceeds Ki_app and Cheng-Prusoff breaks down):
        v_i / v_0 = 1 - ((Et + I + Ki_app) - sqrt((Et + I + Ki_app)^2 - 4*Et*I)) / (2*Et)
      Compares Morrison Ki_app against 4PL IC50, computes the tight-binding
      regime ratio [E]_t / Ki_app, and optionally converts Ki_app -> true Ki
      via competitive factor (1 + [S]/Km) alongside naive Cheng-Prusoff bias.
  - Mode `saturation`:
      Fits 1-Site and 2-Site equilibrium saturation ligand binding (+ optional
      nonspecific linear slope NS*[L]) via nonlinear least squares and selects
      the parsimonious model by small-sample AICc and Akaike weights.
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


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def morrison_frac(I: np.ndarray, Et: float, Ki_app: float) -> np.ndarray:
    Et_s = max(Et, 1e-12)
    Ki_s = max(Ki_app, 1e-12)
    b = Et_s + I + Ki_s
    disc = np.maximum(b * b - 4.0 * Et_s * I, 0.0)
    return 1.0 - (b - np.sqrt(disc)) / (2.0 * Et_s)


def hill_4pl_inhib(I: np.ndarray, top: float, bottom: float, ic50: float, hill: float) -> np.ndarray:
    ratio = np.power(np.maximum(I, 1e-15) / max(ic50, 1e-15), np.clip(hill, 0.2, 6.0))
    return bottom + (top - bottom) / (1.0 + ratio)


def one_site_bind(L: np.ndarray, bmax: float, kd: float, ns: float) -> np.ndarray:
    return (bmax * L) / (max(kd, 1e-12) + L) + ns * L


def two_site_bind(L: np.ndarray, bmax1: float, kd1: float, bmax2: float, kd2: float, ns: float) -> np.ndarray:
    return (bmax1 * L) / (max(kd1, 1e-12) + L) + (bmax2 * L) / (max(kd2, 1e-12) + L) + ns * L


def calc_aicc(rss: float, n: int, k: int) -> float:
    rss_c = max(rss, 1e-15)
    aic = n * math.log(rss_c / n) + 2 * k
    if n - k - 1 > 0:
        return aic + (2 * k * (k + 1)) / (n - k - 1)
    return aic + 2 * k * (k + 1)


def fit_morrison_group(
    I_raw: np.ndarray,
    v_raw: np.ndarray,
    enzyme_conc: Optional[float],
    substrate_conc: Optional[float],
    km: Optional[float],
) -> Tuple[Dict[str, object], np.ndarray, np.ndarray, np.ndarray]:
    agg = pd.DataFrame({"I": I_raw, "v": v_raw}).groupby("I", as_index=False)["v"].mean().sort_values("I")
    I = np.maximum(agg["I"].values.astype(float), 0.0)
    v = agg["v"].values.astype(float)

    # Normalize to v0 (use I==0 rows if present, else max velocity)
    if len(I) < 4:
        raise ValueError(f"Morrison inhibition requires >= 4 unique inhibitor concentrations (got {len(I)}).")
    zero_mask = I <= 0
    v0 = float(np.mean(v[zero_mask])) if np.any(zero_mask) else float(np.max(v))
    if v0 <= 0:
        raise ValueError("Reference uninhibited velocity v0 must be > 0.")
    frac = v / v0

    pos_I = I[I > 0]
    if len(pos_I) == 0:
        raise ValueError("Morrison inhibition requires at least one positive inhibitor concentration.")
    med_I = float(np.median(pos_I))
    max_I = float(np.max(pos_I))
    ss_tot = float(np.sum((frac - frac.mean()) ** 2))
    max_inhib = 1.0 - float(np.min(frac))

    # Guard completely inactive / flat curves so curve_fit does not return bogus boundary Ki_app & negative R^2
    if ss_tot < 1e-12 or max_inhib < 0.05:
        pred_flat = np.full_like(frac, float(np.mean(frac)))
        rec = {
            "n_points": len(I),
            "v0_ref": round(v0, 5),
            "enzyme_conc_et": round(float(enzyme_conc), 6) if (enzyme_conc is not None and enzyme_conc > 0) else np.nan,
            "ki_app_morrison": np.nan,
            "ki_app_se": np.nan,
            "ic50_4pl": np.nan,
            "hill_slope": np.nan,
            "et_over_ki_app": np.nan,
            "binding_regime": "NO_INHIBITION",
            "ki_true_competitive": np.nan,
            "ki_cheng_prusoff_naive": np.nan,
            "cheng_prusoff_bias_pct": np.nan,
            "morrison_r2": np.nan,
        }
        return rec, I, frac, pred_flat

    # Fit Morrison (either fixed [E]_t or jointly fitted [E]_t)
    if enzyme_conc is not None and enzyme_conc > 0:
        et_fixed = float(enzyme_conc)
        popt_m, pcov_m = curve_fit(
            lambda x, ki: morrison_frac(x, et_fixed, ki),
            I, frac,
            p0=[max(med_I * 0.2, 1e-6)],
            bounds=([1e-12], [max_I * 100.0]),
            maxfev=20000,
        )
        et_fit = et_fixed
        ki_app = float(popt_m[0])
        ki_se = float(math.sqrt(pcov_m[0, 0])) if (np.isfinite(pcov_m[0, 0]) and pcov_m[0, 0] >= 0) else np.nan
    else:
        popt_m, pcov_m = curve_fit(
            morrison_frac, I, frac,
            p0=[max(med_I * 0.5, 1e-6), max(med_I * 0.2, 1e-6)],
            bounds=([1e-12, 1e-12], [max_I * 10.0, max_I * 100.0]),
            maxfev=20000,
        )
        et_fit, ki_app = float(popt_m[0]), float(popt_m[1])
        ki_se = float(math.sqrt(pcov_m[1, 1])) if (np.isfinite(pcov_m[1, 1]) and pcov_m[1, 1] >= 0) else np.nan

    pred_m = morrison_frac(I, et_fit, ki_app)
    ss_res_m = float(np.sum((frac - pred_m) ** 2))
    ss_tot = float(np.sum((frac - frac.mean()) ** 2))
    r2_m = 1.0 - ss_res_m / max(ss_tot, 1e-12)

    # Fit 4PL Hill IC50 for comparison
    ic50 = hill_n = np.nan
    try:
        popt_h, _ = curve_fit(
            hill_4pl_inhib, np.maximum(I, 1e-12), frac,
            p0=[1.0, 0.0, max(med_I, 1e-6), 1.0],
            bounds=([0.5, -0.2, 1e-12, 0.2], [1.5, 0.5, max_I * 100.0, 6.0]),
            maxfev=15000,
        )
        ic50, hill_n = float(popt_h[2]), float(popt_h[3])
    except Exception:
        ic50 = et_fit / 2.0 + ki_app

    et_over_ki = et_fit / max(ki_app, 1e-12)
    regime = "TIGHT_BINDING (Morrison required)" if et_over_ki >= 0.1 else "CLASSICAL (Cheng-Prusoff valid)"

    ki_true = ki_cp = cp_bias_pct = np.nan
    if substrate_conc is not None and km is not None and km > 0:
        factor = 1.0 + substrate_conc / km
        ki_true = ki_app / factor
        if np.isfinite(ic50):
            ki_cp = ic50 / factor
            cp_bias_pct = 100.0 * (ki_cp - ki_true) / max(ki_true, 1e-12)

    rec = {
        "n_points": len(I),
        "v0_ref": round(v0, 5),
        "enzyme_conc_et": round(et_fit, 6),
        "ki_app_morrison": round(ki_app, 6),
        "ki_app_se": round(ki_se, 6) if np.isfinite(ki_se) else np.nan,
        "ic50_4pl": round(ic50, 6) if np.isfinite(ic50) else np.nan,
        "hill_slope": round(hill_n, 3) if np.isfinite(hill_n) else np.nan,
        "et_over_ki_app": round(et_over_ki, 3),
        "binding_regime": regime,
        "ki_true_competitive": round(ki_true, 6) if np.isfinite(ki_true) else np.nan,
        "ki_cheng_prusoff_naive": round(ki_cp, 6) if np.isfinite(ki_cp) else np.nan,
        "cheng_prusoff_bias_pct": round(cp_bias_pct, 2) if np.isfinite(cp_bias_pct) else np.nan,
        "morrison_r2": round(r2_m, 4),
    }
    return rec, I, frac, pred_m


def fit_saturation_group(L_raw: np.ndarray, y_raw: np.ndarray, include_ns: bool) -> Tuple[Dict[str, object], np.ndarray, np.ndarray, np.ndarray]:
    agg = pd.DataFrame({"L": L_raw, "y": y_raw}).groupby("L", as_index=False)["y"].mean().sort_values("L")
    L = np.maximum(agg["L"].values.astype(float), 0.0)
    y = agg["y"].values.astype(float)
    n = len(L)
    if n < 5:
        raise ValueError(f"Saturation binding requires >= 5 unique ligand concentrations (got {n}).")

    ymax = float(np.max(y))
    ymin = float(np.min(y))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    if ss_tot < 1e-12 or (ymax - ymin) < 1e-6 or ymax <= 0:
        pred_flat = np.full_like(y, float(np.mean(y)))
        rec = {
            "n_points": n,
            "best_model": "NO_BINDING",
            "bmax_1": 0.0,
            "kd_1": np.nan,
            "bmax_2": np.nan,
            "kd_2": np.nan,
            "ns_slope": 0.0,
            "aicc_one_site": np.nan,
            "aicc_two_site": np.nan,
            "delta_aicc_1_minus_2": np.nan,
            "r2": np.nan,
        }
        return rec, L, y, pred_flat

    lmed = float(np.median(L[L > 0])) if np.any(L > 0) else 1.0
    lmax = float(np.max(L)) if np.max(L) > 0 else 10.0

    # Model 1: One-site (+ optional NS)
    if include_ns:
        p1, _ = curve_fit(one_site_bind, L, y, p0=[ymax, lmed, 0.0], bounds=([0.0, 1e-12, 0.0], [ymax * 5.0, lmax * 50.0, ymax / max(lmax, 1e-6) * 2.0]), maxfev=20000)
        pred1 = one_site_bind(L, *p1)
        k1 = 3
    else:
        p1_s, _ = curve_fit(lambda x, bm, kd: one_site_bind(x, bm, kd, 0.0), L, y, p0=[ymax, lmed], bounds=([0.0, 1e-12], [ymax * 5.0, lmax * 50.0]), maxfev=20000)
        p1 = np.array([p1_s[0], p1_s[1], 0.0])
        pred1 = one_site_bind(L, *p1)
        k1 = 2
    rss1 = float(np.sum((y - pred1) ** 2))
    aicc1 = calc_aicc(rss1, n, k1)
    r2_1 = 1.0 - rss1 / max(ss_tot, 1e-12)

    # Model 2: Two-site (+ optional NS)
    aicc2 = np.inf
    p2 = None
    pred2 = None
    r2_2 = np.nan
    if n >= (7 if include_ns else 6):
        try:
            if include_ns:
                p2, _ = curve_fit(
                    two_site_bind, L, y,
                    p0=[ymax * 0.5, lmed * 0.1, ymax * 0.5, lmed * 5.0, 0.0],
                    bounds=([0.0, 1e-12, 0.0, 1e-12, 0.0], [ymax * 5.0, lmax * 50.0, ymax * 5.0, lmax * 50.0, ymax / max(lmax, 1e-6) * 2.0]),
                    maxfev=30000,
                )
                pred2 = two_site_bind(L, *p2)
                k2 = 5
            else:
                p2_s, _ = curve_fit(
                    lambda x, b1, k1_, b2, k2_: two_site_bind(x, b1, k1_, b2, k2_, 0.0), L, y,
                    p0=[ymax * 0.5, lmed * 0.1, ymax * 0.5, lmed * 5.0],
                    bounds=([0.0, 1e-12, 0.0, 1e-12], [ymax * 5.0, lmax * 50.0, ymax * 5.0, lmax * 50.0]),
                    maxfev=30000,
                )
                p2 = np.array([p2_s[0], p2_s[1], p2_s[2], p2_s[3], 0.0])
                pred2 = two_site_bind(L, *p2)
                k2 = 4
            rss2 = float(np.sum((y - pred2) ** 2))
            aicc2 = calc_aicc(rss2, n, k2)
            r2_2 = 1.0 - rss2 / max(ss_tot, 1e-12)
        except Exception:
            aicc2 = np.inf

    use_two = bool(p2 is not None and (aicc2 + 2.0 < aicc1))
    delta_aicc = float(aicc1 - aicc2) if np.isfinite(aicc2) else 0.0
    if use_two and p2 is not None:
        # Order sites so Kd1 <= Kd2 (high-affinity site 1 first)
        if p2[1] <= p2[3]:
            bm1, kd1, bm2, kd2, ns = [float(v) for v in p2]
        else:
            bm2, kd2, bm1, kd1, ns = [float(v) for v in p2]
        rec = {
            "n_points": n,
            "best_model": "Two-Site",
            "bmax_1": round(bm1, 4),
            "kd_1": round(kd1, 6),
            "bmax_2": round(bm2, 4),
            "kd_2": round(kd2, 6),
            "ns_slope": round(ns, 6),
            "aicc_one_site": round(aicc1, 3),
            "aicc_two_site": round(aicc2, 3),
            "delta_aicc_1_minus_2": round(delta_aicc, 3),
            "r2": round(r2_2, 4),
        }
        return rec, L, y, pred2
    else:
        rec = {
            "n_points": n,
            "best_model": "One-Site",
            "bmax_1": round(float(p1[0]), 4),
            "kd_1": round(float(p1[1]), 6),
            "bmax_2": np.nan,
            "kd_2": np.nan,
            "ns_slope": round(float(p1[2]), 6),
            "aicc_one_site": round(aicc1, 3),
            "aicc_two_site": round(aicc2, 3) if np.isfinite(aicc2) else np.nan,
            "delta_aicc_1_minus_2": round(delta_aicc, 3),
            "r2": round(r2_1, 4),
        }
        return rec, L, y, pred1


def make_figure(mode: str, curves: List[Tuple[str, np.ndarray, np.ndarray, np.ndarray]], conc_unit: str, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=180)
    plt.rcParams.update({"font.size": 9.5})
    cmap = plt.get_cmap("tab10")

    if mode == "morrison":
        has_pos_x = False
        for i, (name, I, frac, pred) in enumerate(curves[:10]):
            col = cmap(i % 10)
            pos = I > 0
            if np.any(pos):
                has_pos_x = True
                axes[0].scatter(I[pos], frac[pos], color=col, s=26, alpha=0.8)
                axes[0].plot(I[pos], pred[pos], color=col, linewidth=1.9, label=name)
            axes[1].scatter(I, frac - pred, color=col, s=24, alpha=0.8, label=name)
        if has_pos_x:
            axes[0].set_xscale("log")
        axes[0].set_xlabel(f"Inhibitor Concentration ({conc_unit})")
        axes[0].set_ylabel("Fractional Activity (v_i / v_0)")
        axes[0].set_title("A. Morrison Tight-Binding Dose–Response Fit", fontweight="bold")
        axes[0].legend(frameon=False, fontsize=8.3)

        axes[1].axhline(0.0, color="#334155", linestyle="--", linewidth=1.0)
        axes[1].set_xlabel(f"Inhibitor Concentration ({conc_unit})")
        axes[1].set_ylabel("Residual (Observed − Morrison Fit)")
        axes[1].set_title("B. Fit Residuals Diagnostic", fontweight="bold")
        axes[1].legend(frameon=False, fontsize=8.3)
    else:
        for i, (name, L, y, pred) in enumerate(curves[:10]):
            col = cmap(i % 10)
            axes[0].scatter(L, y, color=col, s=26, alpha=0.8)
            axes[0].plot(L, pred, color=col, linewidth=1.9, label=name)
            # Scatchard diagnostic (Bound/Free vs Bound)
            pos = (L > 0) & (y > 0)
            if np.any(pos):
                axes[1].scatter(y[pos], y[pos] / L[pos], color=col, s=24, alpha=0.8, label=name)
        axes[0].set_xlabel(f"Ligand Concentration ({conc_unit})")
        axes[0].set_ylabel("Bound Signal")
        axes[0].set_title("A. Equilibrium Saturation Binding Fit (AICc Best)", fontweight="bold")
        axes[0].legend(frameon=False, fontsize=8.3)

        axes[1].set_xlabel("Bound Signal (B)")
        axes[1].set_ylabel("Bound / Free (B / [L])")
        axes[1].set_title("B. Scatchard Diagnostic (Curved = 2-Site / Cooperativity)", fontweight="bold")
        axes[1].legend(frameon=False, fontsize=8.3)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Morrison Tight-Binding Inhibition & 1-Site/2-Site Saturation Binding Analysis."
    )
    parser.add_argument("--binding_data", required=True, help="TSV/CSV with conc (inhibitor/ligand), response (velocity/bound), and optional compound/condition column.")
    parser.add_argument("--output_dir", required=True, help="Output directory for parameter table, fitted curves, and 2-panel figure.")
    parser.add_argument("--mode", choices=["morrison", "saturation"], default="morrison", help="Analysis mode: morrison (tight-binding) or saturation (1-site vs 2-site) (default: morrison).")
    parser.add_argument("--enzyme_conc", type=float, default=None, help="Known total enzyme concentration [E]_t in same units as inhibitor conc (optional; fitted if omitted).")
    parser.add_argument("--substrate_conc", type=float, default=None, help="Optional substrate concentration [S] to convert Ki_app -> competitive Ki.")
    parser.add_argument("--km", type=float, default=None, help="Optional Michaelis constant Km (same units as [S]) for competitive Ki conversion.")
    parser.add_argument("--include_nonspecific", nargs="?", const="true", default="false", help="Include linear nonspecific binding term NS*[L] in saturation mode.")
    parser.add_argument("--conc_unit", default="nM", help="Concentration unit label for plots (default: nM).")
    args = parser.parse_args()
    include_nonspecific = str(args.include_nonspecific).strip().lower() in {"true", "1", "yes", "y"}

    in_path = Path(args.binding_data)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)
    c_col = pick_col(df, ["conc", "inhibitor_conc", "ligand_conc", "concentration", "dose", "i", "l"])
    y_col = pick_col(df, ["response", "velocity", "activity", "frac_activity", "bound", "signal", "v", "y"])
    g_col = pick_col(df, ["compound", "inhibitor", "ligand", "condition", "sample", "group"])

    if not (c_col and y_col):
        print("ERROR: Input must contain conc/inhibitor_conc/ligand_conc and response/velocity/bound columns.", file=sys.stderr)
        sys.exit(1)

    df = df.copy()
    df["conc"] = pd.to_numeric(df[c_col], errors="coerce")
    df["resp"] = pd.to_numeric(df[y_col], errors="coerce")
    df = df.dropna(subset=["conc", "resp"])
    if df.empty:
        print("ERROR: No valid numeric concentration/response rows found.", file=sys.stderr)
        sys.exit(1)
    df["group"] = df[g_col].astype(str).str.strip() if g_col else "Series_1"

    fit_rows = []
    pred_rows = []
    curves = []
    try:
        for grp, sub in df.groupby("group"):
            if args.mode == "morrison":
                rec, x, y_obs, y_pred = fit_morrison_group(sub["conc"].values, sub["resp"].values, args.enzyme_conc, args.substrate_conc, args.km)
            else:
                rec, x, y_obs, y_pred = fit_saturation_group(sub["conc"].values, sub["resp"].values, include_nonspecific)
            fit_rows.append({"compound": grp, **rec})
            curves.append((grp, x, y_obs, y_pred))
            for xi, yi, pi in zip(x, y_obs, y_pred):
                pred_rows.append({"compound": grp, "conc": xi, "observed": round(float(yi), 6), "predicted": round(float(pi), 6)})
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)

    fit_df = pd.DataFrame(fit_rows)
    fit_df.to_csv(out_dir / "tight_binding_fits.tsv", sep="\t", index=False)
    pd.DataFrame(pred_rows).to_csv(out_dir / "tight_binding_predictions.tsv", sep="\t", index=False)
    make_figure(args.mode, curves, args.conc_unit, out_dir / "tight_binding_overview.png")

    print(f"Tight-binding / saturation analysis ({args.mode}) complete across {len(fit_df)} compound(s).")
    for _, r in fit_df.iterrows():
        if args.mode == "morrison":
            print(f"  {r['compound']}: Ki_app={r['ki_app_morrison']} {args.conc_unit}, Et={r['enzyme_conc_et']}, IC50={r['ic50_4pl']} ({r['binding_regime']}, R²={r['morrison_r2']})")
        else:
            print(f"  {r['compound']}: {r['best_model']} | Bmax1={r['bmax_1']}, Kd1={r['kd_1']} {args.conc_unit} (R²={r['r2']})")


if __name__ == "__main__":
    main()
