#!/usr/bin/env python3
"""
Compartmental Pharmacokinetic (PK) Multiple-Dose Steady-State Simulator & Target Attainment.

Implements exact analytical compartmental superposition (Rowland & Tozer; Gibaldi & Perrier):
  1. Models:
       - 1-compartment IV bolus, IV infusion (--infusion_duration), or first-order oral (--ka, --bioavail).
       - 2-compartment IV bolus (--q_inter, --v2) with exact alpha/beta macro-rate bi-exponential decay.
  2. Multi-dose superposition across --n_doses at interval --tau (with optional --loading_dose),
     extracting steady-state Cmax_ss, Cmin_ss (trough), Cavg_ss, peak-to-trough ratio,
     accumulation ratio (R_ac = AUC_tau_ss / AUC_0_tau_dose1), and terminal half-life.
  3. Optional log-normal Inter-Individual Variability (IIV) Monte Carlo population simulation
     (--n_subjects, --cv_cl, --cv_v) reporting median + 90% prediction interval (5th-95th pct)
     and Probability of Target Attainment (PTA%) for therapeutic window [--mec, --mtc].
  4. Emits pk_sim_summary.tsv, pk_sim_trajectory.tsv, and pk_sim_profiles.png.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Dict, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def single_dose_conc(
    t: np.ndarray,
    dose: float,
    cl: float,
    v1: float,
    route: str,
    ka: float = 1.0,
    f_bio: float = 1.0,
    t_inf: float = 1.0,
    q_inter: float = 0.0,
    v2: float = 0.0,
) -> np.ndarray:
    c = np.zeros_like(t, dtype=float)
    pos = t >= 0.0
    tp = t[pos]
    if tp.size == 0 or dose <= 0:
        return c

    if q_inter > 0.0 and v2 > 0.0:
        # Exact 2-compartment macro-rate constants (Gibaldi & Perrier, Ch. 2)
        k10 = cl / v1
        k12 = q_inter / v1
        k21 = q_inter / v2
        s = k10 + k12 + k21
        disc = max(s * s - 4.0 * k10 * k21, 0.0)
        sq = math.sqrt(disc)
        alpha = 0.5 * (s + sq)
        beta = 0.5 * (s - sq)
        if abs(alpha - beta) < 1e-9:
            a1, a2 = 1.0 / v1, 0.0
        else:
            a1 = (alpha - k21) / (v1 * (alpha - beta))
            a2 = (k21 - beta) / (v1 * (alpha - beta))

        if route == "iv_bolus":
            c[pos] = dose * (a1 * np.exp(-alpha * tp) + a2 * np.exp(-beta * tp))
        elif route == "iv_infusion":
            rate = dose / max(t_inf, 1e-6)
            during = tp <= t_inf
            cp = np.empty_like(tp)
            td = tp[during]
            ta = tp[~during] - t_inf
            cp[during] = rate * (
                (a1 / max(alpha, 1e-12)) * (1.0 - np.exp(-alpha * td))
                + (a2 / max(beta, 1e-12)) * (1.0 - np.exp(-beta * td))
            )
            c1_end = rate * (a1 / max(alpha, 1e-12)) * (1.0 - math.exp(-alpha * t_inf))
            c2_end = rate * (a2 / max(beta, 1e-12)) * (1.0 - math.exp(-beta * t_inf))
            cp[~during] = c1_end * np.exp(-alpha * ta) + c2_end * np.exp(-beta * ta)
            c[pos] = cp
        else:  # 2-compartment oral (exact tri-exponential convolution)
            term1 = tp * np.exp(-alpha * tp) if abs(ka - alpha) < 1e-7 else (np.exp(-alpha * tp) - np.exp(-ka * tp)) / (ka - alpha)
            term2 = tp * np.exp(-beta * tp) if abs(ka - beta) < 1e-7 else (np.exp(-beta * tp) - np.exp(-ka * tp)) / (ka - beta)
            c[pos] = f_bio * dose * ka * (a1 * term1 + a2 * term2)
        return np.maximum(c, 0.0)

    ke = cl / v1
    if route == "iv_bolus":
        c[pos] = (dose / v1) * np.exp(-ke * tp)
    elif route == "iv_infusion":
        rate = dose / max(t_inf, 1e-6)
        during = tp <= t_inf
        cp = np.empty_like(tp)
        cp[during] = (rate / cl) * (1.0 - np.exp(-ke * tp[during]))
        c_end = (rate / cl) * (1.0 - math.exp(-ke * t_inf))
        cp[~during] = c_end * np.exp(-ke * (tp[~during] - t_inf))
        c[pos] = cp
    else:  # oral
        if abs(ka - ke) < 1e-6:
            c[pos] = (f_bio * dose * ke / v1) * tp * np.exp(-ke * tp)
        else:
            c[pos] = (f_bio * dose * ka / (v1 * (ka - ke))) * (np.exp(-ke * tp) - np.exp(-ka * tp))
    return np.maximum(c, 0.0)


def multi_dose_profile(
    t_grid: np.ndarray,
    dose: float,
    loading_dose: Optional[float],
    tau: float,
    n_doses: int,
    cl: float,
    v1: float,
    route: str,
    ka: float,
    f_bio: float,
    t_inf: float,
    q_inter: float,
    v2: float,
) -> np.ndarray:
    total = np.zeros_like(t_grid, dtype=float)
    for k in range(n_doses):
        d_k = loading_dose if (k == 0 and loading_dose is not None) else dose
        t_shift = t_grid - k * tau
        total += single_dose_conc(t_shift, d_k, cl, v1, route, ka, f_bio, t_inf, q_inter, v2)
    return total


def terminal_half_life(cl: float, v1: float, q_inter: float, v2: float) -> float:
    if q_inter > 0.0 and v2 > 0.0:
        k10 = cl / v1
        k12 = q_inter / v1
        k21 = q_inter / v2
        s = k10 + k12 + k21
        beta = 0.5 * (s - math.sqrt(max(s * s - 4.0 * k10 * k21, 0.0)))
        return math.log(2.0) / max(beta, 1e-12)
    return math.log(2.0) / max(cl / v1, 1e-12)


def trapz_auc(y: np.ndarray, x: np.ndarray) -> float:
    return float(np.trapezoid(y, x)) if hasattr(np, "trapezoid") else float(np.trapz(y, x))


def make_figure(
    t_grid: np.ndarray,
    c_typ: np.ndarray,
    p05: Optional[np.ndarray],
    p50: Optional[np.ndarray],
    p95: Optional[np.ndarray],
    tau: float,
    n_doses: int,
    mec: Optional[float],
    mtc: Optional[float],
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    last_start = (n_doses - 1) * tau
    ss_mask = t_grid >= last_start

    for ax_idx, (ax, mask, title) in enumerate([
        (axes[0], np.ones_like(t_grid, dtype=bool), "A. Multi-Dose PK Trajectory to Steady State"),
        (axes[1], ss_mask, f"B. Steady-State Dosing Interval (Dose {n_doses})"),
    ]):
        t_sub = t_grid[mask] - (last_start if ax_idx == 1 else 0.0)
        if p05 is not None and p95 is not None and p50 is not None:
            ax.fill_between(t_sub, p05[mask], p95[mask], color="#93C5FD", alpha=0.40, label="90% Population PI (5th–95th)")
            ax.plot(t_sub, p50[mask], color="#1D4ED8", linewidth=2.0, label="Population Median")
        else:
            ax.plot(t_sub, c_typ[mask], color="#2563EB", linewidth=2.0, label="Typical Profile")

        if mec is not None:
            ax.axhline(mec, color="#16A34A", linestyle="--", linewidth=1.3, label=f"MEC = {mec:g}")
        if mtc is not None:
            ax.axhline(mtc, color="#DC2626", linestyle="--", linewidth=1.3, label=f"MTC = {mtc:g}")
        if mec is not None and mtc is not None and mtc > mec:
            ax.axhspan(mec, mtc, color="#BBF7D0", alpha=0.18)

        ax.set_xlabel("Time (h)" if ax_idx == 0 else "Time Since Last Dose (h)")
        ax.set_ylabel("Plasma Concentration (mg/L)")
        ax.set_title(title, fontweight="bold")
        ax.legend(frameon=False, fontsize=8.2, loc="best")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compartmental Multi-Dose Steady-State PK Simulator & Therapeutic Window Analysis."
    )
    parser.add_argument("--output_dir", required=True, help="Output directory for PK summary, trajectory table, and figure.")
    parser.add_argument("--dose", type=float, required=True, help="Maintenance dose (mg).")
    parser.add_argument("--tau", type=float, required=True, help="Dosing interval in hours (e.g. 12 or 24).")
    parser.add_argument("--cl", type=float, required=True, help="Clearance CL (L/h).")
    parser.add_argument("--v1", type=float, required=True, help="Central volume of distribution V1 (L).")
    parser.add_argument("--route", choices=["oral", "iv_bolus", "iv_infusion"], default="oral", help="Administration route (default: oral).")
    parser.add_argument("--ka", type=float, default=1.0, help="Oral first-order absorption rate constant ka in h^-1 (default: 1.0).")
    parser.add_argument("--bioavail", type=float, default=1.0, help="Oral bioavailability F in (0, 1] (default: 1.0).")
    parser.add_argument("--infusion_duration", type=float, default=1.0, help="IV infusion duration in hours when route=iv_infusion (default: 1.0).")
    parser.add_argument("--q_inter", type=float, default=0.0, help="Optional 2-compartment inter-compartmental clearance Q (L/h, supported for all routes).")
    parser.add_argument("--v2", type=float, default=0.0, help="Optional 2-compartment peripheral volume V2 (L, supported for all routes).")
    parser.add_argument("--n_doses", type=int, default=10, help="Number of doses to simulate (default: 10).")
    parser.add_argument("--loading_dose", type=float, default=None, help="Optional first-dose loading dose (mg).")
    parser.add_argument("--mec", type=float, default=None, help="Optional Minimum Effective Concentration (mg/L) for %%T > MEC.")
    parser.add_argument("--mtc", type=float, default=None, help="Optional Minimum Toxic Concentration (mg/L) for therapeutic window.")
    parser.add_argument("--n_subjects", type=int, default=1, help="Number of virtual subjects for Monte Carlo IIV simulation (default: 1 = typical only).")
    parser.add_argument("--cv_cl", type=float, default=0.25, help="Inter-individual CV on CL (fraction, default: 0.25).")
    parser.add_argument("--cv_v", type=float, default=0.20, help="Inter-individual CV on V1 (fraction, default: 0.20).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for population simulation (default: 42).")
    args = parser.parse_args()

    if args.dose <= 0 or args.tau <= 0 or args.cl <= 0 or args.v1 <= 0 or args.n_doses < 1:
        print("ERROR: dose, tau, cl, v1 must be > 0 and n_doses >= 1.", file=sys.stderr)
        sys.exit(1)
    if args.q_inter < 0 or args.v2 < 0:
        print("ERROR: q_inter and v2 must be >= 0.", file=sys.stderr)
        sys.exit(1)
    if (args.q_inter > 0) != (args.v2 > 0):
        print("ERROR: Both --q_inter > 0 and --v2 > 0 must be provided together to enable a 2-compartment model.", file=sys.stderr)
        sys.exit(1)
    if args.loading_dose is not None and args.loading_dose <= 0:
        print("ERROR: loading_dose must be > 0 when specified.", file=sys.stderr)
        sys.exit(1)
    if args.cv_cl < 0 or args.cv_v < 0:
        print("ERROR: cv_cl and cv_v must be >= 0.", file=sys.stderr)
        sys.exit(1)
    if args.mec is not None and args.mec < 0:
        print("ERROR: mec must be >= 0.", file=sys.stderr)
        sys.exit(1)
    if args.mtc is not None and args.mtc <= 0:
        print("ERROR: mtc must be > 0.", file=sys.stderr)
        sys.exit(1)
    if args.mec is not None and args.mtc is not None and args.mec >= args.mtc:
        print(f"ERROR: Invalid therapeutic window: mec ({args.mec}) must be strictly less than mtc ({args.mtc}).", file=sys.stderr)
        sys.exit(1)
    if args.route == "oral" and (args.ka <= 0 or not (0.0 < args.bioavail <= 1.0)):
        print("ERROR: For oral route, ka must be > 0 and bioavail in (0, 1].", file=sys.stderr)
        sys.exit(1)
    if args.route == "iv_infusion" and args.infusion_duration <= 0:
        print("ERROR: infusion_duration must be > 0.", file=sys.stderr)
        sys.exit(1)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    pts_per_tau = 120
    t_grid = np.linspace(0.0, args.n_doses * args.tau, args.n_doses * pts_per_tau + 1)
    c_typ = multi_dose_profile(
        t_grid, args.dose, args.loading_dose, args.tau, args.n_doses,
        args.cl, args.v1, args.route, args.ka, args.bioavail, args.infusion_duration, args.q_inter, args.v2,
    )

    dose1_mask = t_grid <= args.tau
    ss_mask = t_grid >= (args.n_doses - 1) * args.tau
    t_d1, c_d1 = t_grid[dose1_mask], c_typ[dose1_mask]
    t_ss, c_ss = t_grid[ss_mask], c_typ[ss_mask]

    auc_d1 = trapz_auc(c_d1, t_d1)
    auc_ss = trapz_auc(c_ss, t_ss)
    cmax_ss = float(np.max(c_ss))
    cmin_ss = float(c_ss[-1])  # trough at end of steady-state interval
    cavg_ss = auc_ss / args.tau
    r_ac = auc_ss / max(auc_d1, 1e-12)
    pt_ratio = (cmax_ss / cmin_ss) if cmin_ss > 1e-9 else np.nan
    thalf = terminal_half_life(args.cl, args.v1, args.q_inter, args.v2)
    pct_above_mec = float(np.mean(c_ss >= args.mec) * 100.0) if args.mec is not None else np.nan
    pct_above_mtc = float(np.mean(c_ss > args.mtc) * 100.0) if args.mtc is not None else np.nan
    pct_in_window = float(np.mean((c_ss >= args.mec) & (c_ss <= args.mtc)) * 100.0) if (args.mec is not None and args.mtc is not None) else np.nan

    # Optional Monte Carlo population IIV
    p05 = p50 = p95 = None
    pta_mec = np.nan
    pta_win = np.nan
    if args.n_subjects > 1:
        rng = np.random.default_rng(args.seed)
        sig_cl = math.sqrt(math.log(1.0 + max(args.cv_cl, 0.0) ** 2))
        sig_v = math.sqrt(math.log(1.0 + max(args.cv_v, 0.0) ** 2))
        cls = args.cl * np.exp(rng.normal(0.0, sig_cl, size=args.n_subjects))
        v1s = args.v1 * np.exp(rng.normal(0.0, sig_v, size=args.n_subjects))
        pop_mat = np.empty((args.n_subjects, len(t_grid)), dtype=float)
        for idx in range(args.n_subjects):
            pop_mat[idx] = multi_dose_profile(
                t_grid, args.dose, args.loading_dose, args.tau, args.n_doses,
                float(cls[idx]), float(v1s[idx]), args.route, args.ka, args.bioavail, args.infusion_duration, args.q_inter, args.v2,
            )
        p05 = np.percentile(pop_mat, 5.0, axis=0)
        p50 = np.percentile(pop_mat, 50.0, axis=0)
        p95 = np.percentile(pop_mat, 95.0, axis=0)
        ss_pop = pop_mat[:, ss_mask]
        if args.mec is not None:
            # Probability that subject achieves >=50% time above MEC at steady state
            pta_mec = float(np.mean(np.mean(ss_pop >= args.mec, axis=1) >= 0.5) * 100.0)
        if args.mec is not None and args.mtc is not None:
            pta_win = float(np.mean((ss_pop[:, -1] >= args.mec) & (np.max(ss_pop, axis=1) <= args.mtc)) * 100.0)

    traj_data: Dict[str, object] = {"time_h": np.round(t_grid, 4), "conc_typical": np.round(c_typ, 5)}
    if p05 is not None:
        traj_data["conc_p05"] = np.round(p05, 5)
        traj_data["conc_p50"] = np.round(p50, 5)
        traj_data["conc_p95"] = np.round(p95, 5)
    pd.DataFrame(traj_data).to_csv(out_dir / "pk_sim_trajectory.tsv", sep="\t", index=False)

    summary = pd.DataFrame([{
        "route": args.route,
        "compartments": 2 if (args.q_inter > 0 and args.v2 > 0) else 1,
        "dose_mg": args.dose,
        "loading_dose_mg": args.loading_dose if args.loading_dose is not None else args.dose,
        "tau_h": args.tau,
        "n_doses": args.n_doses,
        "cl_l_h": args.cl,
        "v1_l": args.v1,
        "half_life_h": round(thalf, 4),
        "cmax_ss": round(cmax_ss, 4),
        "cmin_ss": round(cmin_ss, 4),
        "cavg_ss": round(cavg_ss, 4),
        "peak_trough_ratio": round(pt_ratio, 4) if np.isfinite(pt_ratio) else np.nan,
        "auc_tau_ss": round(auc_ss, 4),
        "accumulation_ratio_rac": round(r_ac, 4),
        "pct_time_above_mec": round(pct_above_mec, 2) if np.isfinite(pct_above_mec) else np.nan,
        "pct_time_in_window": round(pct_in_window, 2) if np.isfinite(pct_in_window) else np.nan,
        "pct_time_above_mtc": round(pct_above_mtc, 2) if np.isfinite(pct_above_mtc) else np.nan,
        "n_subjects": args.n_subjects,
        "pta_50pct_t_above_mec": round(pta_mec, 2) if np.isfinite(pta_mec) else np.nan,
        "pta_full_window_pct": round(pta_win, 2) if np.isfinite(pta_win) else np.nan,
    }])
    summary.to_csv(out_dir / "pk_sim_summary.tsv", sep="\t", index=False)
    make_figure(t_grid, c_typ, p05, p50, p95, args.tau, args.n_doses, args.mec, args.mtc, out_dir / "pk_sim_profiles.png")

    print(f"PK Simulation complete ({args.route}, {args.n_doses} doses of {args.dose:g} mg q{args.tau:g}h, t1/2={thalf:.2f} h).")
    print(f"  Steady-state: Cmax_ss={cmax_ss:.3f}, Cavg_ss={cavg_ss:.3f}, Cmin_ss={cmin_ss:.3f} mg/L | R_ac={r_ac:.2f}")


if __name__ == "__main__":
    main()
