#!/usr/bin/env python3
"""
Non-Compartmental Pharmacokinetic Analysis (NCA) & FDA Bioequivalence (BE).

Implements FDA/EMA & PKNCA / Phoenix WinNonlin standards:
  1. Handles BLQ / <LLOQ strings (mapped to 0.0) and aggregates duplicate
     timepoints per subject before NCA computation.
  2. Cmax, Tmax, Clast, Tlast per subject/profile.
  3. Exact Linear-Up / Log-Down trapezoidal rule for AUC(0->tlast) and
     AUMC(0->tlast), with numerical cancellation guard when c1 ~= c2.
  4. Automated terminal elimination rate constant (lambda_z) via optimal
     log-linear regression maximizing adjusted R^2 (>= 3 positive post-Tmax
     points, negative slope).
  5. Terminal half-life (t1/2 = ln(2)/lambda_z), AUC(0->inf, obs & pred),
     %AUC_extrap QC flag (>20%), CL/F, Vz/F, and MRT(0->inf).
  6. Optional FDA 80%-125% Bioequivalence test (Geometric Mean Ratio + 90% CI
     via pooled-variance two-sample TOST on strictly positive log-transformed
     Cmax, AUC_last, and AUC_inf) when --reference_group is supplied.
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
from scipy.stats import t as student_t


BLQ_TOKENS = {"blq", "bql", "<lloq", "<loq", "lloq", "nd", "bdl"}


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def parse_conc_series(series: pd.Series) -> pd.Series:
    def _conv(v):
        if pd.isna(v):
            return np.nan
        if isinstance(v, str):
            s = v.strip().lower()
            if s in BLQ_TOKENS or s.startswith("<"):
                return 0.0
        return v
    return pd.to_numeric(series.map(_conv), errors="coerce")


def auc_aumc_lin_up_log_down(t: np.ndarray, c: np.ndarray) -> Tuple[float, float]:
    """Exact WinNonlin / PKNCA Linear-Up / Log-Down trapezoidal integration."""
    auc = 0.0
    aumc = 0.0
    for i in range(len(t) - 1):
        t1, t2 = float(t[i]), float(t[i + 1])
        c1, c2 = float(c[i]), float(c[i + 1])
        dt = t2 - t1
        if dt <= 0:
            continue
        # Guard against floating-point cancellation when c1 ~= c2
        if c2 < c1 and c1 > 0 and c2 > 0 and (c1 - c2) / c1 > 1e-6:
            lnc = math.log(c1 / c2)
            auc += dt * (c1 - c2) / lnc
            aumc += dt * (t1 * c1 - t2 * c2) / lnc + (dt ** 2) * (c1 - c2) / (lnc ** 2)
        else:
            auc += 0.5 * (c1 + c2) * dt
            aumc += 0.5 * (t1 * c1 + t2 * c2) * dt
    return auc, aumc


def estimate_lambda_z(t: np.ndarray, c: np.ndarray, tmax_idx: int) -> Tuple[float, float, float, int]:
    """
    WinNonlin / PKNCA automated best-fit adjusted R^2 terminal slope selection.
    Uses >= 3 positive concentrations strictly after Tmax (excluding Tmax itself).
    Returns (lambda_z, intercept_lnC, r2_adj, n_points).
    """
    pos_idx = [i for i in range(tmax_idx + 1, len(t)) if c[i] > 0]
    if len(pos_idx) < 3:
        return np.nan, np.nan, np.nan, 0

    best = (np.nan, np.nan, -np.inf, 0)
    for k in range(3, len(pos_idx) + 1):
        sub = pos_idx[-k:]
        tx = t[sub]
        ly = np.log(c[sub])
        slope, intercept = np.polyfit(tx, ly, 1)
        if slope >= 0:
            continue
        pred = intercept + slope * tx
        ss_res = float(np.sum((ly - pred) ** 2))
        ss_tot = float(np.sum((ly - ly.mean()) ** 2))
        r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
        r2_adj = 1.0 - (1.0 - r2) * (k - 1) / max(k - 2, 1)
        # WinNonlin tie-breaker: prefer more points if within 0.0001 of best R2_adj
        if r2_adj > best[2] - 1e-4:
            best = (-float(slope), float(intercept), float(r2_adj), k)
    return best


def compute_subject_nca(t_raw: np.ndarray, c_raw: np.ndarray, dose: float) -> Dict[str, object]:
    # Aggregate duplicate timepoints per subject
    agg = pd.DataFrame({"t": t_raw, "c": np.maximum(c_raw, 0.0)}).groupby("t", as_index=False)["c"].mean().sort_values("t")
    t = agg["t"].values.astype(float)
    c = agg["c"].values.astype(float)

    pos_mask = c > 0
    if not np.any(pos_mask):
        return {
            "cmax": 0.0, "tmax": np.nan, "clast": 0.0, "tlast": np.nan,
            "auc_last": 0.0, "lambda_z": np.nan, "lambda_z_r2_adj": np.nan,
            "lambda_z_n_pts": 0, "half_life": np.nan, "auc_inf_obs": np.nan,
            "auc_inf_pred": np.nan, "pct_auc_extrap": np.nan, "mrt_inf": np.nan,
            "cl_over_f": np.nan, "vz_over_f": np.nan, "qc_flag": "ALL_BLQ_ZERO",
        }

    cmax_idx = int(np.argmax(c))
    cmax = float(c[cmax_idx])
    tmax = float(t[cmax_idx])
    last_pos = int(np.where(pos_mask)[0][-1])
    tlast = float(t[last_pos])
    clast = float(c[last_pos])

    auc_last, aumc_last = auc_aumc_lin_up_log_down(t[: last_pos + 1], c[: last_pos + 1])
    lz, ln_c0, r2_adj, n_lz = estimate_lambda_z(t, c, cmax_idx)

    if np.isfinite(lz) and lz > 0:
        t_half = math.log(2.0) / lz
        clast_pred = math.exp(float(np.clip(ln_c0 - lz * tlast, -700.0, 700.0)))
        auc_inf_obs = auc_last + clast / lz
        auc_inf_pred = auc_last + clast_pred / lz
        pct_extrap = (clast / lz) / max(auc_inf_obs, 1e-12) * 100.0
        aumc_inf = aumc_last + (tlast * clast) / lz + clast / (lz ** 2)
        mrt_inf = aumc_inf / max(auc_inf_obs, 1e-12)
        cl_f = (dose / auc_inf_obs) if (np.isfinite(dose) and dose > 0) else np.nan
        vz_f = (cl_f / lz) if np.isfinite(cl_f) else np.nan
    else:
        t_half = auc_inf_obs = auc_inf_pred = pct_extrap = mrt_inf = cl_f = vz_f = np.nan

    qc_flag = "OK"
    if not np.isfinite(lz):
        qc_flag = "NO_TERMINAL_PHASE"
    elif pct_extrap > 20.0:
        qc_flag = "HIGH_EXTRAP(>20%)"
    elif r2_adj < 0.85:
        qc_flag = "LOW_TERMINAL_R2"

    return {
        "cmax": round(cmax, 4),
        "tmax": round(tmax, 4),
        "clast": round(clast, 4),
        "tlast": round(tlast, 4),
        "auc_last": round(auc_last, 4),
        "lambda_z": round(lz, 5) if np.isfinite(lz) else np.nan,
        "lambda_z_r2_adj": round(r2_adj, 4) if np.isfinite(r2_adj) else np.nan,
        "lambda_z_n_pts": n_lz,
        "half_life": round(t_half, 4) if np.isfinite(t_half) else np.nan,
        "auc_inf_obs": round(auc_inf_obs, 4) if np.isfinite(auc_inf_obs) else np.nan,
        "auc_inf_pred": round(auc_inf_pred, 4) if np.isfinite(auc_inf_pred) else np.nan,
        "pct_auc_extrap": round(pct_extrap, 2) if np.isfinite(pct_extrap) else np.nan,
        "mrt_inf": round(mrt_inf, 4) if np.isfinite(mrt_inf) else np.nan,
        "cl_over_f": round(cl_f, 4) if np.isfinite(cl_f) else np.nan,
        "vz_over_f": round(vz_f, 4) if np.isfinite(vz_f) else np.nan,
        "qc_flag": qc_flag,
    }


def compute_be_90ci(nca_df: pd.DataFrame, ref_group: str) -> pd.DataFrame:
    """FDA 80%-125% Bioequivalence Geometric Mean Ratio & 90% CI (pooled-variance TOST)."""
    rows = []
    ref = nca_df[nca_df["group"] == ref_group]
    if ref.empty:
        print(f"WARNING: --reference_group '{ref_group}' not found in data; skipping BE table.", file=sys.stderr)
        return pd.DataFrame(rows)

    for grp_name, test in nca_df.groupby("group"):
        if grp_name == ref_group:
            continue
        for param in ["cmax", "auc_last", "auc_inf_obs"]:
            vr_raw = ref[param].dropna().values
            vt_raw = test[param].dropna().values
            vr_raw = vr_raw[vr_raw > 0]
            vt_raw = vt_raw[vt_raw > 0]
            if len(vr_raw) < 2 or len(vt_raw) < 2:
                continue
            v_r = np.log(vr_raw)
            v_t = np.log(vt_raw)
            nr, nt = len(v_r), len(v_t)
            df_pool = nt + nr - 2
            sp2 = ((nt - 1) * float(v_t.var(ddof=1)) + (nr - 1) * float(v_r.var(ddof=1))) / df_pool
            se = math.sqrt(max(sp2 * (1.0 / nt + 1.0 / nr), 0.0))
            diff = float(v_t.mean() - v_r.mean())
            t_crit = float(student_t.ppf(0.95, df_pool))  # 90% two-sided CI
            gmr = math.exp(float(np.clip(diff, -700.0, 700.0))) * 100.0
            ci_lo = math.exp(float(np.clip(diff - t_crit * se, -700.0, 700.0))) * 100.0
            ci_hi = math.exp(float(np.clip(diff + t_crit * se, -700.0, 700.0))) * 100.0
            be_pass = (ci_lo >= 80.0) and (ci_hi <= 125.0)
            rows.append({
                "test_group": grp_name,
                "reference_group": ref_group,
                "parameter": param,
                "n_test": nt,
                "n_ref": nr,
                "gmr_pct": round(gmr, 2),
                "ci90_lower_pct": round(ci_lo, 2),
                "ci90_upper_pct": round(ci_hi, 2),
                "fda_be_80_125": "PASS" if be_pass else "FAIL",
            })
    return pd.DataFrame(rows)


def make_figure(raw_df: pd.DataFrame, out_png: Path, time_unit: str, conc_unit: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=180)
    plt.rcParams.update({"font.size": 9.5})
    cmap = plt.get_cmap("tab10")
    groups = sorted(raw_df["group"].unique())

    for i, grp in enumerate(groups):
        col = cmap(i % 10)
        sub = raw_df[raw_df["group"] == grp]
        agg = sub.groupby("time")["conc"].agg(["mean", "std"]).reset_index().sort_values("time")
        t = agg["time"].values
        m = agg["mean"].values
        s = agg["std"].fillna(0.0).values
        axes[0].errorbar(t, m, yerr=s, marker="o", color=col, linewidth=1.8, capsize=3, label=grp)
        pos = m > 0
        if np.any(pos):
            axes[1].plot(t[pos], m[pos], marker="o", color=col, linewidth=1.8, label=grp)

    axes[0].set_xlabel(f"Time ({time_unit})")
    axes[0].set_ylabel(f"Plasma Concentration ({conc_unit})")
    axes[0].set_title("A. Linear Concentration–Time Profile (Mean ± SD)", fontweight="bold")
    if groups:
        axes[0].legend(frameon=False, fontsize=8.5)

    axes[1].set_yscale("log")
    axes[1].set_xlabel(f"Time ({time_unit})")
    axes[1].set_ylabel(f"Log10 Concentration ({conc_unit})")
    axes[1].set_title("B. Semi-Log Terminal Elimination Profile", fontweight="bold")
    if groups:
        axes[1].legend(frameon=False, fontsize=8.5)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Non-Compartmental Pharmacokinetic Analysis (NCA) & FDA Bioequivalence."
    )
    parser.add_argument("--pk_data", required=True, help="Concentration-time TSV/CSV with subject_id, time, conc, and optional group/formulation and dose.")
    parser.add_argument("--output_dir", required=True, help="Output directory for NCA parameters, summary, optional BE table, and semi-log figure.")
    parser.add_argument("--dose", type=float, default=None, help="Uniform administered dose (overrides or used when dose column is absent).")
    parser.add_argument("--reference_group", default=None, help="Optional reference formulation/group name to compute FDA 80%%-125%% Bioequivalence 90%% CI.")
    parser.add_argument("--time_unit", default="h", help="Time unit label for plots (default: h).")
    parser.add_argument("--conc_unit", default="ng/mL", help="Concentration unit label for plots (default: ng/mL).")
    args = parser.parse_args()

    in_path = Path(args.pk_data)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)
    subj_c = pick_col(df, ["subject_id", "subject", "id", "animal_id", "patient_id"])
    t_c = pick_col(df, ["time", "time_h", "t"])
    c_c = pick_col(df, ["conc", "concentration", "cp", "plasma_conc"])
    g_c = pick_col(df, ["group", "formulation", "treatment", "arm", "cohort"])
    d_c = pick_col(df, ["dose", "dose_mg"])

    if not (t_c and c_c):
        print("ERROR: Input must contain time and conc/concentration columns.", file=sys.stderr)
        sys.exit(1)

    df = df.copy()
    df["subject_id"] = df[subj_c].astype(str).str.strip() if subj_c else "SUBJ_1"
    df["group"] = df[g_c].astype(str).str.strip() if g_c else "Cohort"
    df["time"] = pd.to_numeric(df[t_c], errors="coerce")
    df["conc"] = parse_conc_series(df[c_c])
    df = df.dropna(subset=["time", "conc"])

    nca_rows = []
    for (grp, subj), sub in df.groupby(["group", "subject_id"]):
        if len(sub) < 4:
            continue
        dose_val = float(args.dose) if args.dose is not None else (float(pd.to_numeric(sub[d_c], errors="coerce").dropna().iloc[0]) if (d_c and sub[d_c].notna().any()) else np.nan)
        res = compute_subject_nca(sub["time"].values, sub["conc"].values, dose_val)
        nca_rows.append({"group": grp, "subject_id": subj, "dose": dose_val, **res})

    nca_df = pd.DataFrame(nca_rows)
    if nca_df.empty:
        print("ERROR: No PK profiles with >=4 timepoints found.", file=sys.stderr)
        sys.exit(1)
    nca_df.to_csv(out_dir / "nca_subject_parameters.tsv", sep="\t", index=False)

    sum_rows = []
    for grp, gdf in nca_df.groupby("group"):
        def gmean(s: pd.Series) -> float:
            v = s.dropna().values
            v = v[v > 0]
            return float(np.exp(np.mean(np.log(v)))) if len(v) else np.nan

        sum_rows.append({
            "group": grp,
            "n_subjects": len(gdf),
            "cmax_gmean": round(gmean(gdf["cmax"]), 4) if np.isfinite(gmean(gdf["cmax"])) else np.nan,
            "tmax_median": round(float(gdf["tmax"].median()), 4) if gdf["tmax"].notna().any() else np.nan,
            "auc_last_gmean": round(gmean(gdf["auc_last"]), 4) if np.isfinite(gmean(gdf["auc_last"])) else np.nan,
            "auc_inf_gmean": round(gmean(gdf["auc_inf_obs"]), 4) if np.isfinite(gmean(gdf["auc_inf_obs"])) else np.nan,
            "half_life_mean": round(float(gdf["half_life"].mean()), 4) if gdf["half_life"].notna().any() else np.nan,
            "cl_over_f_gmean": round(gmean(gdf["cl_over_f"]), 4) if np.isfinite(gmean(gdf["cl_over_f"])) else np.nan,
            "vz_over_f_gmean": round(gmean(gdf["vz_over_f"]), 4) if np.isfinite(gmean(gdf["vz_over_f"])) else np.nan,
        })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(out_dir / "nca_group_summary.tsv", sep="\t", index=False)

    if args.reference_group:
        be_df = compute_be_90ci(nca_df, args.reference_group)
        be_df.to_csv(out_dir / "nca_bioequivalence_90ci.tsv", sep="\t", index=False)

    make_figure(df, out_dir / "nca_pk_profiles.png", args.time_unit, args.conc_unit)
    print(f"Computed NCA for {len(nca_df)} subjects across {len(sum_df)} group(s).")
    for _, r in sum_df.iterrows():
        print(f"  {r['group']}: Cmax(GM)={r['cmax_gmean']}, Tmax(med)={r['tmax_median']}{args.time_unit}, AUCinf(GM)={r['auc_inf_gmean']}, t1/2={r['half_life_mean']}{args.time_unit}")


if __name__ == "__main__":
    main()
