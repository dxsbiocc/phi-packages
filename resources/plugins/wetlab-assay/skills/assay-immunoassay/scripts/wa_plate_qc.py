#!/usr/bin/env python3
"""Microplate (96/384-well) HTS QC, Spatial Bias Diagnostics & B-Score Hit Calling.

Methodological references:
  - Zhang JH, Chung TDY & Oldenburg KR (1999) J. Biomol. Screen. 4(2):67-73
    (Z'-factor assay screenability metric).
  - Zhang XD (2007) J. Biomol. Screen. 12(4):497-509
    (SSMD — Strictly Standardized Mean Difference — and robust SSMD* for HTS QC).
  - Brideau C, Gunter B, Pikounis B & Liaw A (2003) J. Biomol. Screen. 8(6):634-647
    (B-score via Tukey two-way median polish for plate spatial bias removal).
  - Malo N et al. (2006) Nat. Biotechnol. 24(2):167-175
    (statistical diagnostics for edge effects and spatial drift in HTS microplates).
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    emit,
    fail,
    read_table,
    resolve_column,
    setup_matplotlib,
    write_artifact,
    write_tsv,
)


def parse_well_coord(well_str: str) -> tuple[int, int]:
    """Parse well ID (e.g. A1, A01, P24) into 0-based (row_idx, col_idx)."""
    s = str(well_str).strip().upper()
    m = re.match(r"^([A-P])0*([1-9][0-9]?)$", s)
    if not m:
        fail(f"Invalid well coordinate '{well_str}' (expected A1..H12 or A1..P24).")
    r_idx = ord(m.group(1)) - ord("A")
    c_idx = int(m.group(2)) - 1
    return r_idx, c_idx


def normalize_well_type(val: Any) -> str:
    s = str(val).strip().lower()
    if s in {"pos", "pos_ctrl", "positive", "positive_control", "high", "max", "pc", "ctrl_pos"}:
        return "pos_ctrl"
    if s in {"neg", "neg_ctrl", "negative", "negative_control", "low", "min", "nc", "dmso", "vehicle", "ctrl_neg"}:
        return "neg_ctrl"
    if s in {"blank", "empty", "background", "blk"}:
        return "blank"
    return "sample"


def tukey_median_polish(mat: np.ndarray, max_iter: int = 30, tol: float = 1e-6) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    """Exact Tukey (1977) / Brideau (2003) two-way median polish on a plate matrix with NaN support."""
    resid = mat.astype(float).copy()
    n_rows, n_cols = resid.shape
    overall = 0.0
    row_eff = np.zeros(n_rows, dtype=float)
    col_eff = np.zeros(n_cols, dtype=float)

    for _ in range(max_iter):
        prev_resid = resid.copy()
        # Row sweep
        r_med = np.array([np.nanmedian(resid[i, :]) if np.any(np.isfinite(resid[i, :])) else 0.0 for i in range(n_rows)])
        resid -= r_med[:, None]
        row_eff += r_med
        c_adj = float(np.nanmedian(col_eff))
        overall += c_adj
        col_eff -= c_adj

        # Column sweep
        c_med = np.array([np.nanmedian(resid[:, j]) if np.any(np.isfinite(resid[:, j])) else 0.0 for j in range(n_cols)])
        resid -= c_med[None, :]
        col_eff += c_med
        r_adj = float(np.nanmedian(row_eff))
        overall += r_adj
        row_eff -= r_adj

        diff = np.nanmax(np.abs(resid - prev_resid)) if np.any(np.isfinite(resid)) else 0.0
        if not math.isfinite(diff) or diff < tol:
            break

    return resid, overall, row_eff, col_eff


def _mad_scaled(arr: np.ndarray) -> float:
    v = arr[np.isfinite(arr)]
    if len(v) == 0:
        return float("nan")
    med = float(np.median(v))
    return float(1.4826 * np.median(np.abs(v - med)))


def analyze_plate(
    plate_id: str,
    df_p: pd.DataFrame,
    n_rows: int,
    n_cols: int,
    hit_threshold: float,
    hit_direction: str,
) -> tuple[dict[str, Any], pd.DataFrame, np.ndarray, np.ndarray]:
    raw_mat = np.full((n_rows, n_cols), np.nan, dtype=float)
    sample_mat = np.full((n_rows, n_cols), np.nan, dtype=float)

    # Aggregate duplicate wells within the same plate by mean instead of silent overwrite
    n_dup_wells = int(df_p.duplicated(subset=["_row", "_col"]).sum())
    if n_dup_wells > 0:
        df_p = (
            df_p.groupby(["_row", "_col"], as_index=False)
            .agg(
                _sig=("_sig", "mean"),
                _wtype=("_wtype", "first"),
                _cid=("_cid", "first"),
            )
        )

    for _, r in df_p.iterrows():
        ri, ci = int(r["_row"]), int(r["_col"])
        if 0 <= ri < n_rows and 0 <= ci < n_cols:
            raw_mat[ri, ci] = float(r["_sig"])
            if r["_wtype"] == "sample":
                sample_mat[ri, ci] = float(r["_sig"])

    # Controls
    pos_vals = df_p.loc[df_p["_wtype"] == "pos_ctrl", "_sig"].to_numpy(dtype=float)
    neg_vals = df_p.loc[df_p["_wtype"] == "neg_ctrl", "_sig"].to_numpy(dtype=float)
    samp_vals = df_p.loc[df_p["_wtype"] == "sample", "_sig"].to_numpy(dtype=float)

    pos_vals = pos_vals[np.isfinite(pos_vals)]
    neg_vals = neg_vals[np.isfinite(neg_vals)]
    samp_vals = samp_vals[np.isfinite(samp_vals)]

    z_prime = robust_z_prime = ssmd = robust_ssmd = sb_ratio = cv_pos = cv_neg = float("nan")
    qc_grade = "No_Controls"

    if len(pos_vals) >= 2 and len(neg_vals) >= 2:
        mu_p, sd_p = float(np.mean(pos_vals)), float(np.std(pos_vals, ddof=1))
        mu_n, sd_n = float(np.mean(neg_vals)), float(np.std(neg_vals, ddof=1))
        med_p, mad_p = float(np.median(pos_vals)), _mad_scaled(pos_vals)
        med_n, mad_n = float(np.median(neg_vals)), _mad_scaled(neg_vals)
        sep = abs(mu_p - mu_n)
        r_sep = abs(med_p - med_n)

        if sep > 1e-12:
            z_prime = 1.0 - 3.0 * (sd_p + sd_n) / sep
        if r_sep > 1e-12:
            robust_z_prime = 1.0 - 3.0 * (mad_p + mad_n) / r_sep

        denom_ssmd = math.sqrt(sd_p ** 2 + sd_n ** 2)
        if denom_ssmd > 1e-12:
            ssmd = (mu_p - mu_n) / denom_ssmd
        r_denom_ssmd = math.sqrt(mad_p ** 2 + mad_n ** 2)
        if r_denom_ssmd > 1e-12:
            robust_ssmd = (med_p - med_n) / r_denom_ssmd

        if abs(mu_n) > 1e-12:
            sb_ratio = mu_p / mu_n
        if abs(mu_p) > 1e-12:
            cv_pos = 100.0 * sd_p / abs(mu_p)
        if abs(mu_n) > 1e-12:
            cv_neg = 100.0 * sd_n / abs(mu_n)

        if math.isfinite(z_prime):
            if z_prime >= 0.5:
                qc_grade = "Excellent"
            elif z_prime >= 0.0:
                qc_grade = "Marginal"
            else:
                qc_grade = "Fail"

    # B-score via Tukey median polish on sample wells (Brideau et al. 2003: exclude controls from polish!)
    # If < 6 sample wells exist, fall back to polishing the full plate matrix.
    polish_input = sample_mat if np.sum(np.isfinite(sample_mat)) >= 6 else raw_mat
    resid_mat, _, row_eff, col_eff = tukey_median_polish(polish_input)
    valid_res = resid_mat[np.isfinite(resid_mat)]
    mad_res = _mad_scaled(valid_res) if len(valid_res) > 0 else float("nan")
    scale_res = mad_res if (math.isfinite(mad_res) and mad_res > 1e-12) else (float(np.std(valid_res, ddof=1)) if len(valid_res) > 1 else float("nan"))
    if math.isfinite(scale_res) and scale_res > 1e-12:
        bscore_mat = resid_mat / scale_res
    else:
        bscore_mat = np.zeros_like(resid_mat)

    # Spatial diagnostics on sample wells: Edge vs Interior Mann-Whitney U + Row/Col Kruskal-Wallis
    df_s = df_p[df_p["_wtype"] == "sample"].copy()
    edge_p = row_p = col_p = float("nan")
    edge_diff_pct = float("nan")
    if len(df_s) >= 6:
        is_edge_s = (
            (df_s["_row"] == 0)
            | (df_s["_row"] == n_rows - 1)
            | (df_s["_col"] == 0)
            | (df_s["_col"] == n_cols - 1)
        )
        e_vals = df_s.loc[is_edge_s, "_sig"].to_numpy(dtype=float)
        i_vals = df_s.loc[~is_edge_s, "_sig"].to_numpy(dtype=float)
        if len(e_vals) >= 2 and len(i_vals) >= 2:
            _, edge_p = stats.mannwhitneyu(e_vals, i_vals, alternative="two-sided")
            med_i = float(np.median(i_vals))
            if abs(med_i) > 1e-12:
                edge_diff_pct = 100.0 * (float(np.median(e_vals)) - med_i) / abs(med_i)

        r_groups = [g["_sig"].to_numpy(dtype=float) for _, g in df_s.groupby("_row") if len(g) >= 2]
        if len(r_groups) >= 2:
            try:
                _, row_p = stats.kruskal(*r_groups)
            except ValueError:
                row_p = 1.0
        c_groups = [g["_sig"].to_numpy(dtype=float) for _, g in df_s.groupby("_col") if len(g) >= 2]
        if len(c_groups) >= 2:
            try:
                _, col_p = stats.kruskal(*c_groups)
            except ValueError:
                col_p = 1.0

    # Per-well normalized output
    samp_med = float(np.median(samp_vals)) if len(samp_vals) > 0 else float(np.nanmedian(raw_mat))
    samp_mad = _mad_scaled(samp_vals) if len(samp_vals) > 0 else _mad_scaled(raw_mat)
    has_ctrl = len(pos_vals) >= 1 and len(neg_vals) >= 1 and abs(float(np.mean(pos_vals)) - float(np.mean(neg_vals))) > 1e-12
    mu_p_c = float(np.mean(pos_vals)) if len(pos_vals) >= 1 else np.nan
    mu_n_c = float(np.mean(neg_vals)) if len(neg_vals) >= 1 else np.nan

    well_rows: list[dict[str, Any]] = []
    for _, r in df_p.iterrows():
        ri, ci = int(r["_row"]), int(r["_col"])
        sig = float(r["_sig"])
        wtype = str(r["_wtype"])
        is_edge = (ri == 0) or (ri == n_rows - 1) or (ci == 0) or (ci == n_cols - 1)
        pct_eff = 100.0 * (sig - mu_n_c) / (mu_p_c - mu_n_c) if has_ctrl else float("nan")
        rob_z = (sig - samp_med) / samp_mad if (math.isfinite(samp_mad) and samp_mad > 1e-12) else 0.0
        bsc = float(bscore_mat[ri, ci]) if (0 <= ri < n_rows and 0 <= ci < n_cols and np.isfinite(bscore_mat[ri, ci])) else float("nan")

        is_hit = False
        if wtype == "sample" and math.isfinite(bsc):
            if hit_direction == "high":
                is_hit = bsc >= hit_threshold
            elif hit_direction == "low":
                is_hit = bsc <= -hit_threshold
            else:
                is_hit = abs(bsc) >= hit_threshold

        well_rows.append({
            "plate_id": plate_id,
            "well": f"{chr(ord('A') + ri)}{ci + 1:02d}",
            "row": chr(ord("A") + ri),
            "col": ci + 1,
            "well_type": wtype,
            "compound_id": r["_cid"],
            "raw_signal": round(sig, 5),
            "pct_effect": round(pct_eff, 2) if math.isfinite(pct_eff) else None,
            "robust_z": round(rob_z, 4),
            "b_score": round(bsc, 4) if math.isfinite(bsc) else None,
            "is_edge": bool(is_edge),
            "is_hit": bool(is_hit),
        })

    well_df = pd.DataFrame(well_rows)
    n_hits = int(well_df["is_hit"].sum())

    summary = {
        "plate_id": plate_id,
        "plate_format": f"{n_rows * n_cols}-well",
        "n_wells": int(len(well_df)),
        "n_samples": int(len(samp_vals)),
        "n_pos_ctrl": int(len(pos_vals)),
        "n_neg_ctrl": int(len(neg_vals)),
        "z_prime": round(z_prime, 4) if math.isfinite(z_prime) else None,
        "robust_z_prime": round(robust_z_prime, 4) if math.isfinite(robust_z_prime) else None,
        "ssmd": round(ssmd, 4) if math.isfinite(ssmd) else None,
        "robust_ssmd": round(robust_ssmd, 4) if math.isfinite(robust_ssmd) else None,
        "s_b_ratio": round(sb_ratio, 4) if math.isfinite(sb_ratio) else None,
        "cv_pos_pct": round(cv_pos, 2) if math.isfinite(cv_pos) else None,
        "cv_neg_pct": round(cv_neg, 2) if math.isfinite(cv_neg) else None,
        "edge_diff_pct": round(edge_diff_pct, 2) if math.isfinite(edge_diff_pct) else None,
        "edge_vs_interior_p": float(edge_p) if math.isfinite(edge_p) else None,
        "row_drift_p": float(row_p) if math.isfinite(row_p) else None,
        "col_drift_p": float(col_p) if math.isfinite(col_p) else None,
        "spatial_bias_flag": bool(
            (math.isfinite(edge_p) and edge_p < 0.01)
            or (math.isfinite(row_p) and row_p < 0.01)
            or (math.isfinite(col_p) and col_p < 0.01)
        ),
        "qc_grade": qc_grade,
        "n_hits": n_hits,
    }
    return summary, well_df, raw_mat, bscore_mat


def make_plate_plot(
    summary: dict[str, Any],
    well_df: pd.DataFrame,
    raw_mat: np.ndarray,
    bscore_mat: np.ndarray,
    out_path: Path,
) -> None:
    plt = setup_matplotlib()
    n_rows, n_cols = raw_mat.shape
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0), dpi=300)

    row_lbls = [chr(ord("A") + i) for i in range(n_rows)]
    col_lbls = [str(j + 1) for j in range(n_cols)]

    im1 = ax1.imshow(raw_mat, cmap="viridis", aspect="auto")
    c1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04)
    c1.set_label("Raw Signal", fontsize=8.5)
    ax1.set_xticks(range(n_cols))
    ax1.set_yticks(range(n_rows))
    ax1.set_xticklabels(col_lbls, fontsize=7.5 if n_cols <= 12 else 6.0)
    ax1.set_yticklabels(row_lbls, fontsize=8.0 if n_rows <= 8 else 6.5)
    zp_s = f"Z'={summary['z_prime']:.3f}" if summary["z_prime"] is not None else "Z'=NA"
    ssmd_s = f"SSMD={summary['ssmd']:.2f}" if summary["ssmd"] is not None else "SSMD=NA"
    ax1.set_title(f"A. Raw Plate Signal ({summary['plate_id']}: {zp_s}, {ssmd_s})", fontsize=10.0, fontweight="bold", loc="left")

    vmax = max(3.5, float(np.nanmax(np.abs(bscore_mat))) if np.any(np.isfinite(bscore_mat)) else 3.5)
    vmax = min(vmax, 10.0)
    im2 = ax2.imshow(bscore_mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    c2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04)
    c2.set_label("B-Score (Median-Polish Residual / MAD)", fontsize=8.5)
    ax2.set_xticks(range(n_cols))
    ax2.set_yticks(range(n_rows))
    ax2.set_xticklabels(col_lbls, fontsize=7.5 if n_cols <= 12 else 6.0)
    ax2.set_yticklabels(row_lbls, fontsize=8.0 if n_rows <= 8 else 6.5)

    # Mark hits with star markers
    hits_df = well_df[well_df["is_hit"]]
    for _, hr in hits_df.iterrows():
        ri = ord(str(hr["row"])) - ord("A")
        ci = int(hr["col"]) - 1
        ax2.text(ci, ri, "*", ha="center", va="center", color="#0F172A", fontsize=11, fontweight="bold")

    edge_s = f"Edge p={summary['edge_vs_interior_p']:.2e}" if summary["edge_vs_interior_p"] is not None else "Edge p=NA"
    ax2.set_title(f"B. B-Score Normalized Map ({summary['n_hits']} Hits, {edge_s})", fontsize=10.0, fontweight="bold", loc="left")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Microplate (96/384-well) HTS QC (Z'-factor, SSMD), spatial bias diagnostics, and B-score hit calling."
    )
    parser.add_argument("--plate_data", required=True, help="Well-level plate table TSV/CSV (well, signal, well_type, optional plate_id, compound_id).")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--plate_format", default="auto", choices=["auto", "96", "384"], help="Microplate format (default auto).")
    parser.add_argument("--hit_threshold", type=float, default=3.0, help="B-score threshold for hit calling (default 3.0).")
    parser.add_argument("--hit_direction", default="both", choices=["both", "high", "low"], help="Hit direction (default both).")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = read_table(args.plate_data)
    well_col = resolve_column(df, ["well", "well_id", "position", "well_pos"], "well", required=False)
    row_col = resolve_column(df, ["row", "row_id"], "row", required=False)
    col_col = resolve_column(df, ["col", "column", "col_id"], "col", required=False)
    sig_col = resolve_column(df, ["signal", "value", "fluorescence", "luminescence", "od", "absorbance", "readout", "intensity"], "signal")
    wtype_col = resolve_column(df, ["well_type", "type", "role", "control_type", "sample_type"], "well_type", required=False)
    plate_col = resolve_column(df, ["plate_id", "plate", "barcode"], "plate_id", required=False)
    cid_col = resolve_column(df, ["compound_id", "sample_id", "sample", "compound", "id"], "compound_id", required=False)

    df = df.copy()
    if well_col:
        coords = df[well_col].map(parse_well_coord)
        df["_row"] = [c[0] for c in coords]
        df["_col"] = [c[1] for c in coords]
    elif row_col and col_col:
        def _parse_r(v: Any) -> int:
            s = str(v).strip().upper()
            if len(s) == 1 and "A" <= s <= "P":
                return ord(s) - ord("A")
            return int(s) - 1
        df["_row"] = df[row_col].map(_parse_r)
        df["_col"] = pd.to_numeric(df[col_col], errors="coerce").astype(int) - 1
    else:
        fail("Input plate table must contain either a 'well' column (e.g. A01) or 'row' + 'col' columns.")

    df["_sig"] = pd.to_numeric(df[sig_col], errors="coerce")
    df = df[df["_sig"].notna()].copy()
    if df.empty:
        fail("No finite numeric signal values found in plate data.")

    df["_wtype"] = df[wtype_col].map(normalize_well_type) if wtype_col else "sample"
    df["_plate"] = df[plate_col].astype(str).str.strip() if plate_col else "Plate_1"
    df["_cid"] = df[cid_col].astype(str).str.strip() if cid_col else ""

    if args.plate_format == "96":
        n_rows, n_cols = 8, 12
    elif args.plate_format == "384":
        n_rows, n_cols = 16, 24
    else:
        max_r = int(df["_row"].max())
        max_c = int(df["_col"].max())
        n_rows, n_cols = (16, 24) if (max_r >= 8 or max_c >= 12) else (8, 12)

    summaries: list[dict[str, Any]] = []
    well_tables: list[pd.DataFrame] = []
    first_plot_pack = None

    for pid, grp in df.groupby("_plate", sort=True):
        s, wdf, rmat, bmat = analyze_plate(
            str(pid), grp, n_rows, n_cols, args.hit_threshold, args.hit_direction
        )
        summaries.append(s)
        well_tables.append(wdf)
        if first_plot_pack is None:
            first_plot_pack = (s, wdf, rmat, bmat)

    sum_df = pd.DataFrame(summaries)
    all_wells_df = pd.concat(well_tables, ignore_index=True)

    sum_path = out_dir / "plate_qc_summary.tsv"
    well_path = out_dir / "plate_well_normalized.tsv"
    fig_path = out_dir / "wa_plate_qc.png"

    params_meta = {
        "plate_format": f"{n_rows * n_cols}-well",
        "hit_threshold": args.hit_threshold,
        "hit_direction": args.hit_direction,
    }
    write_tsv(sum_df, sum_path, tool="wa_plate_qc", title="Microplate HTS QC & Spatial Bias Summary",
              skill="assay-immunoassay", inputs=[args.plate_data], parameters=params_meta)
    write_tsv(all_wells_df, well_path, tool="wa_plate_qc", title="Well-Level B-Score Normalized Plate Data & Hit Calls",
              skill="assay-immunoassay", inputs=[args.plate_data], parameters=params_meta)

    assert first_plot_pack is not None
    make_plate_plot(*first_plot_pack, fig_path)
    write_artifact(fig_path, tool="wa_plate_qc", title="Microplate Raw Signal vs B-Score Normalized Spatial Heatmap",
                   skill="assay-immunoassay", inputs=[args.plate_data], parameters=params_meta)

    top_hits = (
        all_wells_df[all_wells_df["is_hit"]]
        .assign(_abs_b=lambda d: d["b_score"].abs())
        .sort_values("_abs_b", ascending=False)
        .drop(columns=["_abs_b"])
        .head(15)
        .to_dict(orient="records")
    )

    emit({
        "status": "ok",
        "tool": "wa_plate_qc",
        "n_plates": len(summaries),
        "total_hits": int(all_wells_df["is_hit"].sum()),
        "plate_summaries": summaries,
        "top_hits": top_hits,
        "outputs": {
            "plate_qc_summary": str(sum_path),
            "well_normalized": str(well_path),
            "figure": str(fig_path),
        },
    })


if __name__ == "__main__":
    main()
