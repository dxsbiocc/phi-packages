#!/usr/bin/env python3
"""
GCTA-COJO Conditional and Joint Multiple-SNP Analysis from GWAS Summary Statistics.

Implements the exact closed-form matrix equations of:
  Yang et al. (2012) "Conditional and joint multiple-SNP analysis of GWAS
  summary statistics identifies additional variants influencing complex traits",
  Nature Genetics 44(4):369-375.

Modes:
  - slct  : Forward-backward stepwise model selection identifying independent
            locus signals (collinearity R^2 < --collinear_r2, P < --p_thresh).
  - joint : Joint multi-SNP regression on --cond_snps (or all SNPs if omitted).
  - cond  : Conditional association of all remaining SNPs conditioned on --cond_snps.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def load_ld_matrix(path: Path, snp_order: List[str]) -> np.ndarray:
    n_snps = len(snp_order)
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not lines:
        raise ValueError("LD matrix file is empty.")
    sep = "," if "," in lines[0] else None
    try:
        mat = np.loadtxt(path, delimiter=sep)
    except ValueError:
        # Fallback for labeled LD tables with header / row index (e.g. pandas DataFrame)
        df_ld = pd.read_csv(path, sep="," if sep == "," else r"\s+", index_col=0)
        if set(snp_order).issubset(set(df_ld.index.astype(str))) and set(snp_order).issubset(set(df_ld.columns.astype(str))):
            df_ld.index = df_ld.index.astype(str)
            df_ld.columns = df_ld.columns.astype(str)
            df_ld = df_ld.loc[snp_order, snp_order]
        mat = df_ld.apply(pd.to_numeric, errors="coerce").values
    if mat.shape != (n_snps, n_snps) or not np.all(np.isfinite(mat)):
        raise ValueError(f"LD matrix shape {mat.shape} (or non-finite entries) does not match number of SNPs ({n_snps}).")
    # Symmetrize & clip tiny numerical drift
    mat = 0.5 * (mat + mat.T)
    np.fill_diagonal(mat, 1.0)
    return np.clip(mat, -1.0, 1.0)


def estimate_var_y(D: np.ndarray, b: np.ndarray, se: np.ndarray, N: np.ndarray) -> float:
    """Yang et al. (2012) Eq. 10: median phenotypic variance across SNPs."""
    var_y_j = D * (se ** 2) * (N - 1.0) / np.maximum(N, 2.0) + (D / np.maximum(N, 1.0)) * (b ** 2)
    valid = var_y_j[np.isfinite(var_y_j) & (var_y_j > 0)]
    return float(np.median(valid)) if len(valid) > 0 else 1.0


def fit_joint(
    idx: List[int],
    D: np.ndarray,
    R: np.ndarray,
    b: np.ndarray,
    N: np.ndarray,
    var_y: float,
    ridge: float = 1e-6,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Yang et al. (2012) Eqs. 6-9:
      B = D^{1/2} R D^{1/2}  (scaled with min(N_i, N_j) / sqrt(N_i N_j))
      b_J = B^{-1} D b
      sigma_J^2 = (N_eff * var_y - b_J^T D b) / (N_eff - k)
      Var(b_J) = sigma_J^2 * B^{-1}
    """
    k = len(idx)
    d_sub = D[idx]
    b_sub = b[idx]
    n_sub = N[idx]
    r_sub = R[np.ix_(idx, idx)]

    # Exact Yang 2012 off-diagonal scaling by min(N_i, N_j) / sqrt(N_i N_j)
    n_min = np.minimum.outer(n_sub, n_sub)
    n_geom = np.sqrt(np.outer(n_sub, n_sub))
    scale = n_min / np.maximum(n_geom, 1.0)
    B = np.outer(np.sqrt(d_sub), np.sqrt(d_sub)) * r_sub * scale
    B_reg = B + np.eye(k) * (ridge * np.maximum(np.diag(B), 1.0))

    B_inv = np.linalg.inv(B_reg)
    Db = d_sub * b_sub
    b_joint = B_inv @ Db

    n_eff = float(np.median(n_sub))
    rss = max(n_eff * var_y - float(b_joint @ Db), 1e-8)
    sigma2_j = rss / max(n_eff - k, 1.0)
    var_bj = np.maximum(sigma2_j * np.diag(B_inv), 1e-18)
    se_joint = np.sqrt(var_bj)
    p_joint = chi2.sf((b_joint / se_joint) ** 2, df=1)
    r2_joint = max(0.0, min(1.0, float(b_joint @ Db) / max(n_eff * var_y, 1e-12)))
    return b_joint, se_joint, p_joint, r2_joint


def conditional_scan(
    selected: List[int],
    D: np.ndarray,
    R: np.ndarray,
    b: np.ndarray,
    N: np.ndarray,
    var_y: float,
    collinear_r2: float = 0.90,
    ridge: float = 1e-6,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Yang et al. (2012) Eqs. 11-12:
      Condition every SNP j not in `selected` on `selected`.
    Returns (b_cond, se_cond, p_cond, max_r2_with_selected).
    """
    m = len(b)
    b_cond = np.full(m, np.nan)
    se_cond = np.full(m, np.nan)
    p_cond = np.full(m, np.nan)
    r2_col = np.zeros(m)

    if not selected:
        return b.copy(), np.sqrt(np.maximum(var_y / np.maximum(D, 1e-12), 1e-18)), np.ones(m), r2_col

    d2 = D[selected]
    b2 = b[selected]
    n2 = N[selected]
    r22 = R[np.ix_(selected, selected)]
    n_min22 = np.minimum.outer(n2, n2)
    scale22 = n_min22 / np.maximum(np.sqrt(np.outer(n2, n2)), 1.0)
    B22 = np.outer(np.sqrt(d2), np.sqrt(d2)) * r22 * scale22
    B22_reg = B22 + np.eye(len(selected)) * (ridge * np.maximum(np.diag(B22), 1.0))
    B22_inv = np.linalg.inv(B22_reg)
    b2_joint = B22_inv @ (d2 * b2)

    # Also compute R22_inv for multiple collinearity check R_j^2 = r_{j,2}^T R_{22}^{-1} r_{j,2}
    R22_inv = np.linalg.inv(r22 + np.eye(len(selected)) * ridge)
    sel_set = set(selected)

    n_eff2 = float(np.median(n2))
    rss2 = max(n_eff2 * var_y - float(b2_joint @ (d2 * b2)), 1e-8)
    sigma2_cond_base = rss2 / max(n_eff2 - len(selected), 1.0)

    for j in range(m):
        if j in sel_set:
            continue
        r12 = R[j, selected]
        r2_mult = float(r12 @ R22_inv @ r12)
        r2_col[j] = max(0.0, min(1.0, r2_mult))
        if r2_col[j] >= collinear_r2:
            continue

        n12_min = np.minimum(N[j], n2)
        scale12 = n12_min / np.maximum(np.sqrt(N[j] * n2), 1.0)
        B12 = np.sqrt(D[j] * d2) * r12 * scale12
        # Conditional beta: b_{1|2} = b_1 - (B12 @ B22_inv @ (d2 * b2)) / D_1
        bj_c = float(b[j] - (B12 @ b2_joint) / max(D[j], 1e-12))
        # Conditional variance: sigma2 * (D_1 - B12 @ B22_inv @ B12^T) / D_1^2
        schur = float(D[j] - B12 @ B22_inv @ B12)
        if schur <= 1e-9:
            continue
        var_c = sigma2_cond_base / schur
        se_c = math.sqrt(max(var_c, 1e-18))
        p_c = float(chi2.sf((bj_c / se_c) ** 2, df=1))
        b_cond[j] = bj_c
        se_cond[j] = se_c
        p_cond[j] = p_c

    return b_cond, se_cond, p_cond, r2_col


def stepwise_cojo(
    D: np.ndarray,
    R: np.ndarray,
    b: np.ndarray,
    se: np.ndarray,
    p: np.ndarray,
    N: np.ndarray,
    var_y: float,
    p_thresh: float = 5e-8,
    collinear_r2: float = 0.90,
    max_snps: int = 10,
) -> List[int]:
    """Yang et al. (2012) forward-backward stepwise COJO selection."""
    top_idx = int(np.nanargmin(p))
    if not np.isfinite(p[top_idx]) or p[top_idx] > p_thresh:
        return []
    selected = [top_idx]

    for _ in range(max_snps * 3):
        if len(selected) >= max_snps:
            break
        _, _, p_cond, _ = conditional_scan(selected, D, R, b, N, var_y, collinear_r2=collinear_r2)
        valid_mask = np.isfinite(p_cond)
        if not np.any(valid_mask):
            break
        best_j = int(np.nanargmin(p_cond))
        if p_cond[best_j] > p_thresh:
            break
        selected.append(best_j)

        # Backward elimination check in joint model
        while len(selected) > 1:
            _, _, p_joint, _ = fit_joint(selected, D, R, b, N, var_y)
            worst_pos = int(np.argmax(p_joint))
            if p_joint[worst_pos] > p_thresh:
                selected.pop(worst_pos)
            else:
                break

    return selected


def make_figure(
    df: pd.DataFrame,
    selected: List[int],
    p_cond: np.ndarray,
    p_thresh: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 6.4), sharex=True, dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    x = df["BP"].values / 1e6 if "BP" in df.columns else np.arange(len(df))
    xlabel = "Position (Mb)" if "BP" in df.columns else "SNP Index"
    neglog_marg = -np.log10(np.clip(df["P"].values, 1e-300, 1.0))
    neglog_cond = -np.log10(np.clip(np.where(np.isfinite(p_cond), p_cond, 1.0), 1e-300, 1.0))
    thresh_line = -math.log10(p_thresh)

    # Panel A: Marginal
    ax0 = axes[0]
    ax0.scatter(x, neglog_marg, s=26, color="#64748B", alpha=0.75, label="Other SNPs")
    if selected:
        ax0.scatter(x[selected], neglog_marg[selected], s=68, color="#DC2626", marker="D", zorder=5, label="COJO-selected independent signals")
        for idx in selected:
            ax0.annotate(str(df["SNP"].iloc[idx]), (x[idx], neglog_marg[idx]), xytext=(4, 4), textcoords="offset points", fontsize=8, color="#991B1B")
    ax0.axhline(thresh_line, color="#DC2626", linestyle="--", linewidth=1.0, alpha=0.7)
    ax0.set_ylabel("Marginal -log10(P)")
    ax0.set_title("A. Marginal GWAS Locus Signal", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Conditional on selected signals
    ax1 = axes[1]
    ax1.scatter(x, neglog_cond, s=26, color="#2563EB", alpha=0.80, label="Conditional P (given selected SNPs)")
    ax1.axhline(thresh_line, color="#DC2626", linestyle="--", linewidth=1.0, alpha=0.7, label=f"P = {p_thresh:.1e}")
    ax1.set_xlabel(xlabel)
    ax1.set_ylabel("Conditional -log10(P)")
    ax1.set_title("B. Residual Signal After Conditioning on Selected SNPs", fontweight="bold")
    ax1.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="GCTA-COJO Conditional & Joint Multiple-SNP Analysis (Yang et al. 2012)."
    )
    parser.add_argument("--locus_sumstats", required=True, help="Locus GWAS summary stats TSV/CSV (SNP, BETA, SE, P, N, FREQ/MAF, optional BP).")
    parser.add_argument("--ld_matrix", required=True, help="Square M x M LD correlation matrix R matching locus_sumstats row order.")
    parser.add_argument("--output_dir", required=True, help="Output directory for COJO tables and regional plot.")
    parser.add_argument("--mode", choices=["slct", "joint", "cond"], default="slct", help="COJO mode: slct (stepwise), joint, or cond (default: slct).")
    parser.add_argument("--cond_snps", default=None, help="Comma-separated SNP IDs for --mode cond or --mode joint.")
    parser.add_argument("--p_thresh", type=float, default=5e-8, help="P-value threshold for stepwise selection (default: 5e-8).")
    parser.add_argument("--collinear_r2", type=float, default=0.90, help="Collinearity R^2 cutoff for conditional testing (default: 0.90).")
    parser.add_argument("--max_snps", type=int, default=10, help="Maximum independent SNPs to select in slct mode (default: 10).")
    args = parser.parse_args()

    in_path = Path(args.locus_sumstats)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep)

    snp_c = pick_col(df, ["SNP", "RSID", "ID", "MARKERNAME"])
    b_c = pick_col(df, ["BETA", "B", "EFFECT"])
    se_c = pick_col(df, ["SE", "STDERR"])
    p_c = pick_col(df, ["P", "PVAL", "P_VALUE"])
    n_c = pick_col(df, ["N", "NMISS", "NEFF"])
    f_c = pick_col(df, ["FREQ", "EAF", "AF", "MAF", "A1FREQ"])
    bp_c = pick_col(df, ["BP", "POS", "POSITION"])

    if not all([snp_c, b_c, se_c, n_c, f_c]):
        print("ERROR: locus_sumstats must include SNP, BETA, SE, N, and FREQ/EAF/MAF columns.", file=sys.stderr)
        sys.exit(1)

    df = df.copy()
    df["SNP"] = df[snp_c].astype(str).str.strip()
    df["BETA"] = pd.to_numeric(df[b_c], errors="coerce")
    df["SE"] = pd.to_numeric(df[se_c], errors="coerce")
    df["N"] = pd.to_numeric(df[n_c], errors="coerce")
    df["FREQ"] = np.clip(pd.to_numeric(df[f_c], errors="coerce"), 1e-4, 1.0 - 1e-4)
    if p_c:
        df["P"] = pd.to_numeric(df[p_c], errors="coerce")
    else:
        df["P"] = chi2.sf((df["BETA"] / df["SE"]) ** 2, df=1)
    if bp_c:
        df["BP"] = pd.to_numeric(df[bp_c], errors="coerce")

    R = load_ld_matrix(Path(args.ld_matrix), df["SNP"].tolist())
    D = 2.0 * df["FREQ"].values * (1.0 - df["FREQ"].values) * df["N"].values
    b = df["BETA"].values
    se = df["SE"].values
    p = df["P"].values
    N = df["N"].values
    var_y = estimate_var_y(D, b, se, N)

    if args.mode == "slct":
        selected = stepwise_cojo(D, R, b, se, p, N, var_y, p_thresh=args.p_thresh, collinear_r2=args.collinear_r2, max_snps=args.max_snps)
    else:
        if not args.cond_snps:
            print(f"ERROR: --cond_snps is required for --mode {args.mode}.", file=sys.stderr)
            sys.exit(1)
        req = [s.strip() for s in args.cond_snps.split(",") if s.strip()]
        snp_to_idx = {s: i for i, s in enumerate(df["SNP"])}
        missing = [s for s in req if s not in snp_to_idx]
        if missing:
            print(f"ERROR: --cond_snps not found in locus_sumstats: {missing}", file=sys.stderr)
            sys.exit(1)
        selected = [snp_to_idx[s] for s in req]

    # Joint estimates for selected SNPs
    sel_rows = []
    r2_joint = 0.0
    if selected:
        b_j, se_j, p_j, r2_joint = fit_joint(selected, D, R, b, N, var_y)
        for pos, idx in enumerate(selected):
            sel_rows.append({
                "SNP": df["SNP"].iloc[idx],
                "BP": int(df["BP"].iloc[idx]) if "BP" in df.columns and pd.notna(df["BP"].iloc[idx]) else idx,
                "FREQ": float(df["FREQ"].iloc[idx]),
                "b_marginal": float(b[idx]),
                "se_marginal": float(se[idx]),
                "p_marginal": float(p[idx]),
                "b_joint": float(b_j[pos]),
                "se_joint": float(se_j[pos]),
                "p_joint": float(p_j[pos]),
                "locus_r2_joint": r2_joint,
            })
    sel_df = pd.DataFrame(sel_rows)
    sel_df.to_csv(out_dir / "cojo_selected_joint.tsv", sep="\t", index=False)

    # Conditional scan across all SNPs given selected
    b_c_arr, se_c_arr, p_c_arr, r2_col = conditional_scan(selected, D, R, b, N, var_y, collinear_r2=args.collinear_r2)
    cond_df = pd.DataFrame({
        "SNP": df["SNP"],
        "BP": df["BP"] if "BP" in df.columns else np.arange(len(df)),
        "FREQ": df["FREQ"],
        "b_marginal": b,
        "se_marginal": se,
        "p_marginal": p,
        "b_cond": b_c_arr,
        "se_cond": se_c_arr,
        "p_cond": p_c_arr,
        "r2_with_selected": r2_col,
        "is_selected": [i in set(selected) for i in range(len(df))],
    })
    cond_df.to_csv(out_dir / "cojo_conditional.tsv", sep="\t", index=False)
    make_figure(df, selected, p_c_arr, args.p_thresh, out_dir / "cojo_locus_overview.png")

    print(f"GCTA-COJO ({args.mode}) complete on {len(df)} SNPs (est. Var(Y)={var_y:.4f}).")
    print(f"Independent signals selected: {len(selected)} | Joint variance explained R²={r2_joint:.4f}")
    if selected:
        print("Selected SNPs:", ", ".join(df["SNP"].iloc[selected].tolist()))
    summary_payload = {
        "mode": args.mode,
        "n_snps": int(len(df)),
        "var_y": round(float(var_y), 6),
        "n_selected": int(len(selected)),
        "selected_snps": df["SNP"].iloc[selected].tolist() if selected else [],
        "r2_joint": round(float(r2_joint), 6),
        "outputs": {
            "selected_joint_tsv": str(out_dir / "cojo_selected_joint.tsv"),
            "conditional_tsv": str(out_dir / "cojo_conditional.tsv"),
            "figure": str(out_dir / "cojo_locus_overview.png"),
        },
    }
    print(json.dumps(summary_payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
