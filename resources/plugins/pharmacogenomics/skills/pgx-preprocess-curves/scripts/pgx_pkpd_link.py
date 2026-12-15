#!/usr/bin/env python3
"""Direct & Sheiner Effect-Compartment (ke0 Hysteresis) PK/PD Link Modeling.

Methodological references:
  - Sheiner LB, Stanski DR, Vozeh S, Miller RD & Ham J (1979)
    Clin. Pharmacol. Ther. 25(3):358-371
    (simultaneous PK/PD effect-compartment ke0 model).
  - Holford NHG & Sheiner LB (1981) Clin. Pharmacokinet. 6(6):429-453
    (Hill Emax/Imax dose-concentration-effect relationships).
  - Mager DE, Wyska E & Jusko WJ (2003) Drug Metab. Dispos. 31(5):510-518
    (mechanism-based PK/PD models and hysteresis interpretation).
  - Louizos C et al. (2014) J. Pharm. Pharm. Sci. 17(1):34-91
    (counter-clockwise vs clockwise PK/PD hysteresis loop diagnostics).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    bool_arg,
    emit,
    fail,
    read_table,
    setup_matplotlib,
    write_artifact,
)


def _finite_or_none(val: Any) -> float | None:
    if val is None:
        return None
    try:
        x = float(val)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _resolve_col(df: pd.DataFrame, explicit: str | None, candidates: list[str], required: bool = True) -> str | None:
    if explicit:
        if explicit in df.columns:
            return explicit
        lower_map = {c.lower(): c for c in df.columns}
        if explicit.lower() in lower_map:
            return lower_map[explicit.lower()]
        fail(f"Requested column '{explicit}' not found in columns: {list(df.columns)}")
    lower_map = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    if required:
        fail(f"Could not auto-detect required column from {candidates}. Available: {list(df.columns)}")
    return None


def compute_ce_piecewise_linear(times: np.ndarray, cp: np.ndarray, ke0: float) -> np.ndarray:
    """Exact analytical solution of dCe/dt = ke0 * (Cp(t) - Ce(t)) for piecewise-linear Cp(t).

    Assumes Ce(0) = 0 at dosing time t = 0 (standard Sheiner 1979 effect-compartment boundary condition).
    If the first observation time t[0] > 0, integrates from (0, 0) linearly to (t[0], cp[0]).
    """
    n = len(times)
    ce = np.zeros(n, dtype=float)
    if n == 0:
        return ce

    def _step(c_e_prev: float, c0: float, c1: float, dt: float) -> float:
        if dt <= 0.0:
            return c_e_prev
        kdt = ke0 * dt
        if kdt < 1e-6:
            # Taylor expansion for numerical stability when ke0 * dt is tiny
            # 1 - exp(-kdt) = kdt - kdt^2/2 + kdt^3/6
            e_neg = math.exp(-kdt)
            one_minus_e = -math.expm1(-kdt)
            slope = (c1 - c0) / dt
            # dt - (1 - e^-kdt)/ke0 = dt * (kdt/2 - kdt^2/6 + kdt^3/24)
            slope_term = slope * dt * (0.5 * kdt - (kdt * kdt) / 6.0 + (kdt ** 3) / 24.0)
            return c_e_prev * e_neg + c0 * one_minus_e + slope_term
        e_neg = math.exp(-kdt)
        one_minus_e = -math.expm1(-kdt)
        slope = (c1 - c0) / dt
        return c_e_prev * e_neg + c0 * one_minus_e + slope * (dt - one_minus_e / ke0)

    if times[0] > 0.0:
        ce[0] = _step(0.0, 0.0, float(cp[0]), float(times[0]))
    else:
        ce[0] = 0.0

    for i in range(1, n):
        dt = float(times[i] - times[i - 1])
        ce[i] = max(0.0, _step(float(ce[i - 1]), float(cp[i - 1]), float(cp[i]), dt))
    return ce


def hill_pd(conc: np.ndarray, e0: float, emax: float, log10_ec50: float, hill: float, direction: str) -> np.ndarray:
    """Hill Emax (stimulatory) or Imax (inhibitory) pharmacodynamic model."""
    c = np.maximum(np.asarray(conc, dtype=float), 0.0)
    ec50 = 10.0 ** float(log10_ec50)
    # Stable computation of c^h / (ec50^h + c^h)
    ratio = np.zeros_like(c, dtype=float)
    pos = c > 0.0
    if np.any(pos):
        log_r = hill * (np.log(c[pos]) - math.log(ec50))
        log_r = np.clip(log_r, -60.0, 60.0)
        ratio[pos] = 1.0 / (1.0 + np.exp(-log_r))
    if direction == "inhibitory":
        return e0 - emax * ratio
    return e0 + emax * ratio


def signed_hysteresis_area(conc: np.ndarray, effect: np.ndarray) -> float:
    """Normalized signed shoelace area of the closed (conc, effect) trajectory.

    In standard Cartesian coordinates (conc on X, effect on Y):
      - Positive area = counter-clockwise loop (e.g., stimulatory effect lags plasma concentration).
      - Negative area = clockwise loop (e.g., tolerance/desensitization in stimulatory response,
        or equilibration delay in inhibitory response).
    """
    if len(conc) < 3:
        return 0.0
    c_span = float(np.max(conc) - np.min(conc))
    e_span = float(np.max(effect) - np.min(effect))
    if c_span <= 1e-12 or e_span <= 1e-12:
        return 0.0
    x = (conc - np.min(conc)) / c_span
    y = (effect - np.min(effect)) / e_span
    # Shoelace signed area (positive = CCW)
    x_next = np.roll(x, -1)
    y_next = np.roll(y, -1)
    return float(0.5 * np.sum(x * y_next - x_next * y))


def detect_direction(conc: np.ndarray, effect: np.ndarray, requested: str) -> str:
    req = (requested or "auto").strip().lower()
    if req in {"stimulatory", "inhibitory"}:
        return req
    # Compare effect at high concentration vs baseline (t=0 or lowest conc)
    order = np.argsort(conc)
    k = max(1, len(conc) // 4)
    low_eff = float(np.median(effect[order[:k]]))
    high_eff = float(np.median(effect[order[-k:]]))
    return "inhibitory" if high_eff < low_eff else "stimulatory"


def fit_direct_model(
    cp: np.ndarray,
    eff: np.ndarray,
    direction: str,
    fix_hill: bool,
) -> dict[str, Any]:
    pos_c = cp[cp > 0]
    if len(pos_c) == 0:
        fail("Concentration column has no positive values.")
    c_min = float(np.min(pos_c))
    c_max = float(np.max(pos_c))
    log_c_lo = math.log10(c_min) - 2.0
    log_c_hi = math.log10(c_max) + 2.0
    log_c_mid = float(np.median(np.log10(pos_c)))

    e_min, e_max = float(np.min(eff)), float(np.max(eff))
    e_span = max(e_max - e_min, 1e-3)
    e0_init = float(eff[0])
    emax_init = e_span

    e0_lo, e0_hi = e_min - 0.5 * e_span, e_max + 0.5 * e_span
    emax_lo, emax_hi = 0.0, 3.0 * e_span

    best_res = None
    starts_log_ec50 = [log_c_mid - 0.5, log_c_mid, log_c_mid + 0.5]
    starts_hill = [1.0] if fix_hill else [0.8, 1.5, 2.5]

    for lec0 in starts_log_ec50:
        for h0 in starts_hill:
            if fix_hill:
                p0 = np.array([np.clip(e0_init, e0_lo, e0_hi), np.clip(emax_init, emax_lo, emax_hi), np.clip(lec0, log_c_lo, log_c_hi)])
                lb = np.array([e0_lo, emax_lo, log_c_lo])
                ub = np.array([e0_hi, emax_hi, log_c_hi])

                def _resid(p):
                    return hill_pd(cp, p[0], p[1], p[2], 1.0, direction) - eff
            else:
                p0 = np.array([np.clip(e0_init, e0_lo, e0_hi), np.clip(emax_init, emax_lo, emax_hi), np.clip(lec0, log_c_lo, log_c_hi), h0])
                lb = np.array([e0_lo, emax_lo, log_c_lo, 0.2])
                ub = np.array([e0_hi, emax_hi, log_c_hi, 8.0])

                def _resid(p):
                    return hill_pd(cp, p[0], p[1], p[2], p[3], direction) - eff

            try:
                res = optimize.least_squares(_resid, p0, bounds=(lb, ub), max_nfev=2000)
                if best_res is None or res.cost < best_res.cost:
                    best_res = res
            except Exception:
                continue

    if best_res is None:
        fail("Direct PK/PD Hill model failed to converge.")

    p = best_res.x
    e0 = float(p[0])
    emax = float(p[1])
    log10_ec50 = float(p[2])
    hill = 1.0 if fix_hill else float(p[3])
    pred = hill_pd(cp, e0, emax, log10_ec50, hill, direction)
    rss = float(np.sum((eff - pred) ** 2))
    tss = float(np.sum((eff - np.mean(eff)) ** 2))
    n = len(eff)
    k = 3 if fix_hill else 4
    rmse = math.sqrt(rss / max(n, 1))
    r2 = 1.0 - rss / tss if tss > 1e-12 else 0.0
    aic = n * math.log(max(rss / n, 1e-15)) + 2 * k
    aicc = aic + (2 * k * (k + 1)) / max(n - k - 1, 1) if n > k + 1 else float("inf")
    bic = n * math.log(max(rss / n, 1e-15)) + k * math.log(max(n, 2))

    return {
        "e0": e0,
        "emax": emax,
        "ec50": 10.0 ** log10_ec50,
        "log10_ec50": log10_ec50,
        "hill": hill,
        "rss": rss,
        "rmse": rmse,
        "r2": r2,
        "aic": aic,
        "aicc": aicc,
        "bic": bic,
        "k": k,
        "pred": pred,
    }


def fit_effect_compartment_model(
    times: np.ndarray,
    cp: np.ndarray,
    eff: np.ndarray,
    direction: str,
    fix_hill: bool,
    direct_fit: dict[str, Any],
) -> dict[str, Any]:
    pos_c = cp[cp > 0]
    c_min = float(np.min(pos_c))
    c_max = float(np.max(pos_c))
    log_c_lo = math.log10(c_min) - 2.0
    log_c_hi = math.log10(c_max) + 2.0

    t_span = max(float(times[-1] - times[0]), 1e-3)
    # ke0 range scaled cleanly to time span: from very slow equilibration to near-instantaneous
    log_ke0_lo = math.log10(0.05 / t_span)
    log_ke0_hi = math.log10(2000.0 / t_span)

    e_min, e_max = float(np.min(eff)), float(np.max(eff))
    e_span = max(e_max - e_min, 1e-3)
    e0_lo, e0_hi = e_min - 0.5 * e_span, e_max + 0.5 * e_span
    emax_lo, emax_hi = 0.0, 3.0 * e_span

    ke0_grid = np.append(np.linspace(log_ke0_lo + 0.3, log_ke0_hi - 0.5, 6), log_ke0_hi - 0.05)
    starts_hill = [1.0] if fix_hill else [direct_fit["hill"], 1.5]
    best_res = None

    for lke0 in ke0_grid:
        for h0 in starts_hill:
            if fix_hill:
                p0 = np.array([
                    np.clip(direct_fit["e0"], e0_lo, e0_hi),
                    np.clip(direct_fit["emax"], emax_lo, emax_hi),
                    np.clip(direct_fit["log10_ec50"], log_c_lo, log_c_hi),
                    float(lke0),
                ])
                lb = np.array([e0_lo, emax_lo, log_c_lo, log_ke0_lo])
                ub = np.array([e0_hi, emax_hi, log_c_hi, log_ke0_hi])

                def _resid(p):
                    ce = compute_ce_piecewise_linear(times, cp, 10.0 ** p[3])
                    return hill_pd(ce, p[0], p[1], p[2], 1.0, direction) - eff
            else:
                p0 = np.array([
                    np.clip(direct_fit["e0"], e0_lo, e0_hi),
                    np.clip(direct_fit["emax"], emax_lo, emax_hi),
                    np.clip(direct_fit["log10_ec50"], log_c_lo, log_c_hi),
                    np.clip(h0, 0.25, 7.5),
                    float(lke0),
                ])
                lb = np.array([e0_lo, emax_lo, log_c_lo, 0.2, log_ke0_lo])
                ub = np.array([e0_hi, emax_hi, log_c_hi, 8.0, log_ke0_hi])

                def _resid(p):
                    ce = compute_ce_piecewise_linear(times, cp, 10.0 ** p[4])
                    return hill_pd(ce, p[0], p[1], p[2], p[3], direction) - eff

            try:
                res = optimize.least_squares(_resid, p0, bounds=(lb, ub), max_nfev=3000)
                if best_res is None or res.cost < best_res.cost:
                    best_res = res
            except Exception:
                continue

    if best_res is None:
        fail("Sheiner effect-compartment PK/PD model failed to converge.")

    p = best_res.x
    e0 = float(p[0])
    emax = float(p[1])
    log10_ec50 = float(p[2])
    if fix_hill:
        hill = 1.0
        log10_ke0 = float(p[3])
        k = 4
    else:
        hill = float(p[3])
        log10_ke0 = float(p[4])
        k = 5

    ke0 = 10.0 ** log10_ke0
    ce = compute_ce_piecewise_linear(times, cp, ke0)
    pred = hill_pd(ce, e0, emax, log10_ec50, hill, direction)
    rss = float(np.sum((eff - pred) ** 2))
    tss = float(np.sum((eff - np.mean(eff)) ** 2))
    n = len(eff)
    rmse = math.sqrt(rss / max(n, 1))
    r2 = 1.0 - rss / tss if tss > 1e-12 else 0.0
    aic = n * math.log(max(rss / n, 1e-15)) + 2 * k
    aicc = aic + (2 * k * (k + 1)) / max(n - k - 1, 1) if n > k + 1 else float("inf")
    bic = n * math.log(max(rss / n, 1e-15)) + k * math.log(max(n, 2))

    # Asymptotic Gauss-Newton parameter uncertainty (NONMEM/Monolix RSE% QC)
    ke0_rse_pct = None
    ec50_rse_pct = None
    dof = n - k
    if dof > 0 and best_res.jac is not None and rss >= 0.0:
        try:
            s2 = rss / dof
            jtj = best_res.jac.T @ best_res.jac
            cov = s2 * np.linalg.pinv(jtj, rcond=1e-10)
            se_vec = np.sqrt(np.maximum(np.diag(cov), 0.0))
            ec50_rse_pct = float(100.0 * math.log(10.0) * se_vec[2])
            ke0_idx = 3 if fix_hill else 4
            ke0_rse_pct = float(100.0 * math.log(10.0) * se_vec[ke0_idx])
        except Exception:
            pass

    return {
        "e0": e0,
        "emax": emax,
        "ec50": 10.0 ** log10_ec50,
        "log10_ec50": log10_ec50,
        "hill": hill,
        "ke0": ke0,
        "t_half_ke0": math.log(2.0) / ke0,
        "ke0_rse_pct": _finite_or_none(round(ke0_rse_pct, 2)) if ke0_rse_pct is not None else None,
        "ec50_rse_pct": _finite_or_none(round(ec50_rse_pct, 2)) if ec50_rse_pct is not None else None,
        "rss": rss,
        "rmse": rmse,
        "r2": r2,
        "aic": aic,
        "aicc": aicc,
        "bic": bic,
        "k": k,
        "ce": ce,
        "pred": pred,
    }


def analyze_profile(
    subject_id: str,
    times: np.ndarray,
    cp: np.ndarray,
    eff: np.ndarray,
    direction_req: str,
    fix_hill: bool,
) -> tuple[dict[str, Any], pd.DataFrame]:
    # Sort by time and aggregate duplicate time points by mean
    df_sub = pd.DataFrame({"time": times, "conc": cp, "effect": eff})
    df_sub = df_sub.dropna().sort_values("time")
    df_sub = df_sub.groupby("time", as_index=False).mean()
    if len(df_sub) < 6:
        fail(f"Subject '{subject_id}' has fewer than 6 unique time points ({len(df_sub)}). Need >= 6 for PK/PD link modeling.")

    t = df_sub["time"].to_numpy(dtype=float)
    c = np.maximum(df_sub["conc"].to_numpy(dtype=float), 0.0)
    e = df_sub["effect"].to_numpy(dtype=float)

    direction = detect_direction(c, e, direction_req)
    d_fit = fit_direct_model(c, e, direction, fix_hill)
    ec_fit = fit_effect_compartment_model(t, c, e, direction, fix_hill, d_fit)

    # Nested F-test (Effect-compartment has 1 extra parameter: ke0)
    n = len(t)
    df_den = n - ec_fit["k"]
    if df_den > 0 and ec_fit["rss"] < d_fit["rss"] and ec_fit["rss"] > 1e-15:
        f_stat = ((d_fit["rss"] - ec_fit["rss"]) / 1.0) / (ec_fit["rss"] / df_den)
        f_pval = float(stats.f.sf(f_stat, 1, df_den))
    elif ec_fit["rss"] <= 1e-15 and d_fit["rss"] > 1e-12:
        f_stat = float("inf")
        f_pval = 0.0
    else:
        f_stat = 0.0
        f_pval = 1.0

    area_direct = signed_hysteresis_area(c, e)
    area_effect = signed_hysteresis_area(ec_fit["ce"], e)
    # For stimulatory response: CCW (area > 0) = equilibration lag; CW (area < 0) = tolerance
    # For inhibitory response: CW (area < 0) = equilibration lag; CCW (area > 0) = tolerance
    if abs(area_direct) < 0.02:
        hyst_dir = "none"
        hyst_mech = "no_hysteresis"
    elif area_direct > 0:
        hyst_dir = "counter_clockwise"
        hyst_mech = "equilibration_delay_or_indirect" if direction == "stimulatory" else "tolerance_or_desensitization"
    else:
        hyst_dir = "clockwise"
        hyst_mech = "tolerance_or_desensitization" if direction == "stimulatory" else "equilibration_delay_or_indirect"

    collapse_pct = (
        100.0 * (1.0 - abs(area_effect) / abs(area_direct))
        if abs(area_direct) > 1e-6
        else 0.0
    )

    delta_aic = d_fit["aic"] - ec_fit["aic"]
    delta_aicc = (
        d_fit["aicc"] - ec_fit["aicc"]
        if (math.isfinite(d_fit["aicc"]) and math.isfinite(ec_fit["aicc"]))
        else delta_aic
    )
    ic_criterion = delta_aicc if math.isfinite(delta_aicc) else delta_aic
    preferred_model = "effect_compartment" if (ic_criterion >= 2.0 and f_pval < 0.05) else "direct"
    ke0_rse = ec_fit["ke0_rse_pct"]
    ident_qc = (
        "Well_Identified" if (ke0_rse is not None and ke0_rse <= 50.0)
        else "Moderate_Uncertainty" if (ke0_rse is not None and ke0_rse <= 100.0)
        else "Poorly_Identified"
    )

    summary = {
        "subject_id": subject_id,
        "n_timepoints": int(n),
        "direction": direction,
        "preferred_model": preferred_model,
        "identifiability_qc": ident_qc,
        "direct_e0": round(d_fit["e0"], 4),
        "direct_emax": round(d_fit["emax"], 4),
        "direct_ec50": round(d_fit["ec50"], 5),
        "direct_hill": round(d_fit["hill"], 4),
        "direct_r2": round(d_fit["r2"], 4),
        "direct_rmse": round(d_fit["rmse"], 4),
        "direct_aic": round(d_fit["aic"], 3),
        "direct_bic": round(d_fit["bic"], 3),
        "effect_e0": round(ec_fit["e0"], 4),
        "effect_emax": round(ec_fit["emax"], 4),
        "effect_ec50": round(ec_fit["ec50"], 5),
        "ec50_rse_pct": ec_fit["ec50_rse_pct"],
        "effect_hill": round(ec_fit["hill"], 4),
        "ke0": round(ec_fit["ke0"], 5),
        "ke0_rse_pct": ke0_rse,
        "t_half_ke0": round(ec_fit["t_half_ke0"], 4),
        "effect_r2": round(ec_fit["r2"], 4),
        "effect_rmse": round(ec_fit["rmse"], 4),
        "effect_aic": round(ec_fit["aic"], 3),
        "effect_bic": round(ec_fit["bic"], 3),
        "delta_aic": round(delta_aic, 3),
        "delta_aicc": _finite_or_none(round(delta_aicc, 3)) if math.isfinite(delta_aicc) else None,
        "f_stat": _finite_or_none(round(f_stat, 4)) if math.isfinite(f_stat) else None,
        "f_pvalue": float(f_pval),
        "hysteresis_area_cp": round(area_direct, 4),
        "hysteresis_area_ce": round(area_effect, 4),
        "hysteresis_direction": hyst_dir,
        "hysteresis_mechanism": hyst_mech,
        "hysteresis_collapse_pct": round(collapse_pct, 2),
    }

    pred_df = pd.DataFrame({
        "subject_id": subject_id,
        "time": t,
        "cp": c,
        "ce": np.round(ec_fit["ce"], 6),
        "effect_obs": e,
        "effect_pred_direct": np.round(d_fit["pred"], 6),
        "effect_pred_effect": np.round(ec_fit["pred"], 6),
        "resid_direct": np.round(e - d_fit["pred"], 6),
        "resid_effect": np.round(e - ec_fit["pred"], 6),
    })
    return summary, pred_df


def make_pkpd_plot(
    rep_summary: dict[str, Any],
    rep_pred: pd.DataFrame,
    time_unit: str,
    conc_unit: str,
    effect_unit: str,
    out_path: Path,
) -> None:
    plt = setup_matplotlib()
    if plt is None:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=300)

    cp = rep_pred["cp"].to_numpy(dtype=float)
    ce = rep_pred["ce"].to_numpy(dtype=float)
    eff = rep_pred["effect_obs"].to_numpy(dtype=float)
    t = rep_pred["time"].to_numpy(dtype=float)

    # Panel A: Hysteresis Loop Collapse (E vs Cp vs E vs Ce)
    ax1.plot(cp, eff, "--o", color="#94A3B8", markersize=4.5, linewidth=1.2, alpha=0.85, label="Observed E vs Plasma Cp (hysteresis)")
    # Directional arrows along Cp loop
    step = max(1, len(cp) // 6)
    for i in range(0, len(cp) - 1, step):
        ax1.annotate(
            "",
            xy=(cp[i + 1], eff[i + 1]),
            xytext=(cp[i], eff[i]),
            arrowprops={"arrowstyle": "->", "color": "#64748B", "lw": 1.0, "alpha": 0.75},
        )

    ax1.scatter(ce, eff, color="#0F766E", s=38, zorder=4, edgecolors="#0F172A", linewidths=0.5, label="Observed E vs Effect-Site Ce")

    # Smooth fitted Hill curve on Ce
    c_grid = np.linspace(0.0, max(float(np.max(cp)), float(np.max(ce)), 1e-6) * 1.05, 200)
    hill_curve = hill_pd(
        c_grid,
        rep_summary["effect_e0"],
        rep_summary["effect_emax"],
        math.log10(max(rep_summary["effect_ec50"], 1e-12)),
        rep_summary["effect_hill"],
        rep_summary["direction"],
    )
    ax1.plot(c_grid, hill_curve, color="#0F766E", linewidth=2.0, zorder=3, label="Fitted Hill Curve (Effect-Site)")

    ax1.set_xlabel(f"Concentration ({conc_unit})", fontsize=9.5)
    ax1.set_ylabel(f"Effect ({effect_unit})", fontsize=9.5)
    ax1.set_title(
        f"A. Hysteresis Loop Collapse ({rep_summary['subject_id']})",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    annot_txt = (
        f"ke0 = {rep_summary['ke0']:.3f} {time_unit}^-1 (t1/2 = {rep_summary['t_half_ke0']:.2f} {time_unit})\n"
        f"EC50 = {rep_summary['effect_ec50']:.3g} {conc_unit}, Hill = {rep_summary['effect_hill']:.2f}\n"
        f"dAIC = {rep_summary['delta_aic']:.1f}, Collapse = {rep_summary['hysteresis_collapse_pct']:.1f}%"
    )
    ax1.text(
        0.03, 0.97, annot_txt,
        transform=ax1.transAxes, va="top", ha="left", fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "alpha": 0.92},
    )
    ax1.legend(frameon=False, fontsize=7.5, loc="lower right")

    # Panel B: Time-Course Overlay
    ax2_c = ax2.twinx()
    l1 = ax2_c.plot(t, cp, ":", color="#64748B", linewidth=1.4, label=f"Plasma Cp ({conc_unit})")
    l2 = ax2_c.plot(t, ce, "-.", color="#2563EB", linewidth=1.4, alpha=0.85, label=f"Effect-Site Ce ({conc_unit})")
    ax2_c.set_ylabel(f"Concentration ({conc_unit})", fontsize=9, color="#475569")
    ax2_c.tick_params(axis="y", labelcolor="#475569")

    l3 = ax2.scatter(t, eff, color="#0F172A", s=34, zorder=5, label="Observed Effect")
    l4 = ax2.plot(t, rep_pred["effect_pred_direct"], "--", color="#DC2626", linewidth=1.5, label=f"Direct Fit (R2={rep_summary['direct_r2']:.3f})")
    l5 = ax2.plot(t, rep_pred["effect_pred_effect"], "-", color="#0F766E", linewidth=2.1, label=f"Effect-Comp Fit (R2={rep_summary['effect_r2']:.3f})")

    ax2.set_xlabel(f"Time ({time_unit})", fontsize=9.5)
    ax2.set_ylabel(f"Effect ({effect_unit})", fontsize=9.5, color="#0F172A")
    ax2.set_title("B. PK/PD Time-Course Trajectory", fontsize=10.5, fontweight="bold", loc="left")

    handles = [l3] + l4 + l5 + l1 + l2
    labels = [h.get_label() for h in handles]
    ax2.legend(handles, labels, frameon=False, fontsize=7.3, loc="upper right")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Direct vs Sheiner Effect-Compartment (ke0 hysteresis) PK/PD Link Modeling."
    )
    parser.add_argument("--pkpd_data", required=True, help="Input PK/PD time-concentration-effect TSV/CSV.")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--time_col", default=None, help="Time column name (auto-detected if omitted).")
    parser.add_argument("--conc_col", default=None, help="Plasma concentration column name (auto-detected if omitted).")
    parser.add_argument("--effect_col", default=None, help="Pharmacodynamic effect column name (auto-detected if omitted).")
    parser.add_argument("--subject_col", default=None, help="Optional subject/profile ID column.")
    parser.add_argument(
        "--direction",
        default="auto",
        choices=["auto", "stimulatory", "inhibitory"],
        help="PD response direction (default auto).",
    )
    parser.add_argument(
        "--fix_hill",
        nargs="?",
        const="true",
        default="false",
        help="Fix Hill slope gamma = 1.0 (default false).",
    )
    parser.add_argument("--time_unit", default="h", help="Time unit label (default h).")
    parser.add_argument("--conc_unit", default="ng/mL", help="Concentration unit label (default ng/mL).")
    parser.add_argument("--effect_unit", default="Effect", help="Effect unit label (default Effect).")
    args = parser.parse_args()

    fix_hill = bool_arg(args.fix_hill)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = read_table(args.pkpd_data)
    if df.empty:
        fail("Input PK/PD table is empty.")

    time_col = _resolve_col(df, args.time_col, ["time", "time_h", "t", "hours", "hr"])
    conc_col = _resolve_col(df, args.conc_col, ["conc", "cp", "concentration", "plasma_conc", "c_plasma"])
    eff_col = _resolve_col(df, args.effect_col, ["effect", "pd", "response", "efficacy", "biomarker"])
    subj_col = _resolve_col(df, args.subject_col, ["subject_id", "subject", "id", "patient_id", "profile"], required=False)

    df[time_col] = pd.to_numeric(df[time_col], errors="coerce")
    df[conc_col] = pd.to_numeric(df[conc_col], errors="coerce")
    df[eff_col] = pd.to_numeric(df[eff_col], errors="coerce")
    df = df.dropna(subset=[time_col, conc_col, eff_col]).copy()
    if len(df) < 6:
        fail(f"Need at least 6 valid (time, conc, effect) rows (got {len(df)}).")

    summaries: list[dict[str, Any]] = []
    pred_tables: list[pd.DataFrame] = []

    if subj_col and df[subj_col].nunique() > 1:
        for sid, grp in df.groupby(subj_col, sort=True):
            if len(grp[time_col].unique()) < 6:
                continue
            s, p = analyze_profile(
                str(sid),
                grp[time_col].to_numpy(dtype=float),
                grp[conc_col].to_numpy(dtype=float),
                grp[eff_col].to_numpy(dtype=float),
                args.direction,
                fix_hill,
            )
            summaries.append(s)
            pred_tables.append(p)
        if not summaries:
            fail("No subject had >= 6 unique time points for PK/PD modeling.")
        # Also fit pooled mean profile across subjects only on aligned timestamps (>=2 subjects)
        t_counts = df.groupby(time_col)[subj_col].nunique()
        aligned_times = t_counts[t_counts >= 2].index
        pooled = df[df[time_col].isin(aligned_times)].groupby(time_col, as_index=False)[[conc_col, eff_col]].mean()
        if len(pooled) >= 6:
            s_pool, p_pool = analyze_profile(
                "POOLED_MEAN",
                pooled[time_col].to_numpy(dtype=float),
                pooled[conc_col].to_numpy(dtype=float),
                pooled[eff_col].to_numpy(dtype=float),
                args.direction,
                fix_hill,
            )
            summaries.append(s_pool)
            pred_tables.append(p_pool)
    else:
        sid = str(df[subj_col].iloc[0]) if subj_col else "Profile_1"
        s, p = analyze_profile(
            sid,
            df[time_col].to_numpy(dtype=float),
            df[conc_col].to_numpy(dtype=float),
            df[eff_col].to_numpy(dtype=float),
            args.direction,
            fix_hill,
        )
        summaries.append(s)
        pred_tables.append(p)

    comp_df = pd.DataFrame(summaries)
    all_pred_df = pd.concat(pred_tables, ignore_index=True)

    comp_path = out_dir / "pkpd_model_comparison.tsv"
    pred_path = out_dir / "pkpd_predictions.tsv"
    fig_path = out_dir / "pkpd_hysteresis.png"

    comp_df.to_csv(comp_path, sep="\t", index=False)
    all_pred_df.to_csv(pred_path, sep="\t", index=False)

    params_meta = {
        "time_col": time_col,
        "conc_col": conc_col,
        "effect_col": eff_col,
        "subject_col": subj_col,
        "direction": args.direction,
        "fix_hill": fix_hill,
    }
    write_artifact(
        comp_path,
        tool="pgx_pkpd_link",
        title="Direct vs Effect-Compartment (ke0) PK/PD Model Comparison",
        skill="pgx-preprocess-curves",
        inputs=[args.pkpd_data],
        parameters=params_meta,
        shape=comp_df.shape,
    )
    write_artifact(
        pred_path,
        tool="pgx_pkpd_link",
        title="PK/PD Observed and Fitted Trajectories (Cp, Ce, Effect)",
        skill="pgx-preprocess-curves",
        inputs=[args.pkpd_data],
        parameters=params_meta,
        shape=all_pred_df.shape,
    )

    # Plot representative profile (POOLED_MEAN if present, otherwise first subject)
    rep_idx = len(summaries) - 1 if summaries[-1]["subject_id"] == "POOLED_MEAN" else 0
    make_pkpd_plot(summaries[rep_idx], pred_tables[rep_idx], args.time_unit, args.conc_unit, args.effect_unit, fig_path)
    write_artifact(
        fig_path,
        tool="pgx_pkpd_link",
        title="PK/PD Hysteresis Loop Collapse & Time-Course Diagnostic Plot",
        skill="pgx-preprocess-curves",
        inputs=[args.pkpd_data],
        parameters=params_meta,
    )

    n_effect_pref = sum(1 for s in summaries if s["preferred_model"] == "effect_compartment")
    emit({
        "status": "ok",
        "tool": "pgx_pkpd_link",
        "n_profiles": len(summaries),
        "n_effect_compartment_preferred": n_effect_pref,
        "representative_profile": summaries[rep_idx],
        "profiles": summaries[:10],
        "outputs": {
            "model_comparison": str(comp_path),
            "predictions": str(pred_path),
            "figure": str(fig_path),
        },
    })


if __name__ == "__main__":
    main()
