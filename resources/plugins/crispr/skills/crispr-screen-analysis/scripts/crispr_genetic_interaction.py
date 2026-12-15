#!/usr/bin/env python3
"""Combinatorial Dual-Guide CRISPR Genetic Interaction & Synthetic Lethality Analysis.

Computes single-KO phenotypes from NTC-anchored constructs, fits a robust quadratic
(Horlbeck et al. 2018) or additive expected double-KO fitness model, scores construct-
and gene-pair-level genetic interactions (GI / epistasis), and calls Synthetic Lethal
and Buffering gene pairs via empirical-Bayes moderated t-tests + BH FDR.

Methodological references:
  - Horlbeck, M. A. et al. Mapping the genetic landscape of human cells.
    Cell 174, 953-967.e22 (2018). (Quadratic expected fitness model & GI Z-score)
  - Shen, J. P. et al. Combinatorial CRISPR-Cas9 screens for de novo mapping of
    genetic interactions. Nature Methods 14, 573-576 (2017). (Dual-sgRNA GI scoring)
  - Smyth, G. K. Linear models and empirical Bayes methods for assessing differential
    expression in microarray experiments. Stat. Appl. Genet. Mol. Biol. 3, Art. 3 (2004).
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
PLUGIN_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(PLUGIN_ROOT / "lib"))

from _common import (  # noqa: E402
    bh_fdr,
    deseq_size_factors,
    emit,
    fail,
    parse_col_list,
    pick_col,
    read_table,
    setup_matplotlib,
    write_artifact,
)

GENE_A_CANDS = ["gene_a", "gene1", "target_a", "gene_1", "target1"]
GENE_B_CANDS = ["gene_b", "gene2", "target_b", "gene_2", "target2"]
PAIR_ID_CANDS = ["pair_id", "construct", "construct_id", "sgrna_pair", "id", "sgrna"]


def _clean_json(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, dict):
        return {str(k): _clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean_json(v) for v in obj]
    return str(obj)


def _is_ntc(gene: str, prefixes: tuple[str, ...]) -> bool:
    u = str(gene).strip().upper()
    if not u:
        return False
    for p in prefixes:
        if u == p or u.startswith(p + "_") or u.startswith(p + "-") or u.startswith(p + ".") or u.startswith(p + ":"):
            return True
        if re.match(rf"^{re.escape(p)}\d+$", u):
            return True
    return False


def _fit_huber_quadratic(x: np.ndarray, y: np.ndarray, max_iter: int = 25) -> np.ndarray:
    """Fit y ~ c0 + c1*x + c2*x^2 via IRLS with Huber weights (robust to true GI outliers)."""
    X = np.column_stack([np.ones_like(x), x, x ** 2])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    for _ in range(max_iter):
        resid = y - X @ coef
        scale = float(np.median(np.abs(resid - np.median(resid)))) * 1.4826
        if not np.isfinite(scale) or scale < 1e-8:
            break
        k = 1.345 * scale
        abs_r = np.abs(resid)
        w = np.where(abs_r <= k, 1.0, k / np.maximum(abs_r, 1e-12))
        Xw = X * w[:, None]
        yw = y * w
        try:
            new_coef = np.linalg.solve(Xw.T @ X + 1e-10 * np.eye(3), Xw.T @ y)
        except np.linalg.LinAlgError:
            break
        if np.max(np.abs(new_coef - coef)) < 1e-7:
            coef = new_coef
            break
        coef = new_coef
    return coef


def _plot_gi_overview(
    construct_df: pd.DataFrame,
    pair_df: pd.DataFrame,
    quad_coef: np.ndarray | None,
    expected_model: str,
    fdr_alpha: float,
    gi_cutoff: float,
    out_png: Path,
) -> None:
    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0))

    # Panel A: Observed vs Additive-Sum Double-KO Fitness with expected curve
    ax = axes[0]
    dko = construct_df[construct_df["construct_type"] == "double_ko"].copy()
    pair_class_map = dict(zip(pair_df["gene_pair"], pair_df["classification"]))
    dko["cls"] = dko["gene_pair"].map(pair_class_map).fillna("Neutral")

    palette = {"Neutral": "#94a3b8", "Synthetic Lethal": "#c0392b", "Buffering": "#1f618d"}
    for cls, alpha_v, sz in (("Neutral", 0.45, 18), ("Buffering", 0.88, 34), ("Synthetic Lethal", 0.88, 34)):
        sub = dko[dko["cls"] == cls]
        if not sub.empty:
            ax.scatter(
                sub["additive_expected"],
                sub["obs_lfc"],
                s=sz,
                color=palette[cls],
                alpha=alpha_v,
                edgecolors="white" if cls != "Neutral" else "none",
                linewidths=0.4,
                label=cls,
            )

    if not dko.empty:
        xs = np.linspace(float(dko["additive_expected"].min()), float(dko["additive_expected"].max()), 120)
        if expected_model == "quadratic" and quad_coef is not None:
            ys = quad_coef[0] + quad_coef[1] * xs + quad_coef[2] * (xs ** 2)
            ax.plot(xs, ys, color="#1e293b", lw=1.6, ls="--", label="Quadratic Expected Fit")
        else:
            ax.plot(xs, xs, color="#1e293b", lw=1.6, ls="--", label="Additive Expected (y=x)")

    ax.set_xlabel("Additive Single-KO Sum (f_A + f_B)")
    ax.set_ylabel("Observed Double-KO Fitness (Log2FC)")
    ax.set_title("A. Double-KO Fitness vs Expected Model", fontweight="bold")
    ax.legend(frameon=False, fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25, ls=":")

    # Panel B: Gene-Pair GI Volcano Plot
    ax2 = axes[1]
    neg_log_fdr = -np.log10(np.clip(pair_df["fdr"].to_numpy(dtype=float), 1e-300, 1.0))
    for cls, alpha_v, sz in (("Neutral", 0.55, 22), ("Buffering", 0.92, 42), ("Synthetic Lethal", 0.92, 42)):
        mask = pair_df["classification"] == cls
        if mask.any():
            ax2.scatter(
                pair_df.loc[mask, "mean_gi"],
                neg_log_fdr[mask],
                s=sz,
                color=palette[cls],
                alpha=alpha_v,
                edgecolors="white" if cls != "Neutral" else "none",
                linewidths=0.4,
                label=f"{cls} (n={int(mask.sum())})",
            )

    ax2.axhline(-math.log10(fdr_alpha), color="#64748b", lw=0.9, ls="--")
    ax2.axvline(-gi_cutoff, color="#c0392b", lw=0.8, ls=":")
    ax2.axvline(gi_cutoff, color="#1f618d", lw=0.8, ls=":")

    # Annotate top hits
    sig_pairs = pair_df[pair_df["classification"] != "Neutral"].copy()
    sig_pairs = sig_pairs.reindex(sig_pairs["mean_gi"].abs().sort_values(ascending=False).index).head(10)
    for idx, row in sig_pairs.iterrows():
        y_v = float(-math.log10(max(float(row["fdr"]), 1e-300)))
        ax2.annotate(
            str(row["gene_pair"]),
            xy=(float(row["mean_gi"]), y_v),
            xytext=(0, 5),
            textcoords="offset points",
            ha="center",
            fontsize=7.6,
            fontweight="bold",
            color="#1e293b",
        )

    ax2.set_xlabel("Mean Genetic Interaction Score (Obs - Exp Log2FC)")
    ax2.set_ylabel("-log10(BH FDR)")
    ax2.set_title("B. Genetic Interaction Volcano Plot", fontweight="bold")
    ax2.legend(frameon=False, fontsize=8.0, loc="upper right")
    ax2.grid(alpha=0.25, ls=":")

    fig.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Combinatorial dual-guide CRISPR genetic interaction & synthetic lethality analysis."
    )
    parser.add_argument("--input", required=True, help="Dual-guide count matrix or precomputed LFC table (TSV/CSV).")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--mode", choices=["auto", "counts", "lfc"], default="auto", help="Input data mode (default auto).")
    parser.add_argument("--treatment_cols", nargs="+", default=None, help="Endpoint/treatment count column(s).")
    parser.add_argument("--control_cols", nargs="+", default=None, help="Baseline/T0/control count column(s).")
    parser.add_argument("--lfc_cols", nargs="+", default=None, help="Precomputed replicate LFC column(s) (for mode=lfc).")
    parser.add_argument("--gene_a_col", default="", help="Gene A column name (auto-detected if omitted).")
    parser.add_argument("--gene_b_col", default="", help="Gene B column name (auto-detected if omitted).")
    parser.add_argument("--pair_id_col", default="", help="Construct/pair ID column name (optional).")
    parser.add_argument(
        "--ntc_prefix",
        default="NTC,NonTargeting,NEG,CTRL,Safe",
        help="Comma-separated non-targeting control prefixes (default NTC,NonTargeting,NEG,CTRL,Safe).",
    )
    parser.add_argument(
        "--expected_model",
        choices=["quadratic", "additive"],
        default="quadratic",
        help="Expected double-KO fitness model (default quadratic, Horlbeck et al. 2018).",
    )
    parser.add_argument("--pseudocount", type=float, default=5.0, help="Pseudocount for log2FC in count mode (default 5.0).")
    parser.add_argument("--fdr_alpha", type=float, default=0.05, help="BH FDR threshold (default 0.05).")
    parser.add_argument("--gi_cutoff", type=float, default=0.5, help="Minimum |mean_gi| to call SL/Buffering (default 0.5).")
    parser.add_argument("--min_constructs", type=int, default=1, help="Minimum constructs per gene pair (default 1).")
    args = parser.parse_args()

    if not (0.0 < args.fdr_alpha < 1.0):
        fail("--fdr_alpha must be in (0, 1)")
    if args.gi_cutoff < 0:
        fail("--gi_cutoff must be >= 0")
    if args.pseudocount <= 0:
        fail("--pseudocount must be > 0")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = read_table(args.input)
    cols = list(df.columns)
    gene_a_col = pick_col(cols, args.gene_a_col, GENE_A_CANDS, required=True)
    gene_b_col = pick_col(cols, args.gene_b_col, GENE_B_CANDS, required=True)
    pair_id_col = pick_col(cols, args.pair_id_col, PAIR_ID_CANDS, required=False)

    t_cols = parse_col_list(args.treatment_cols)
    c_cols = parse_col_list(args.control_cols)
    l_cols = parse_col_list(args.lfc_cols)

    resolved_mode = args.mode
    if resolved_mode == "auto":
        if l_cols:
            resolved_mode = "lfc"
        elif t_cols and c_cols:
            resolved_mode = "counts"
        else:
            fail("Specify either --treatment_cols + --control_cols (counts mode) or --lfc_cols (lfc mode).")

    # Drop rows with missing/empty gene_a or gene_b before matrix extraction
    valid_gene_mask = (
        df[gene_a_col].notna()
        & df[gene_b_col].notna()
        & (df[gene_a_col].astype(str).str.strip() != "")
        & (df[gene_b_col].astype(str).str.strip() != "")
    )
    df = df.loc[valid_gene_mask].reset_index(drop=True)
    if df.empty:
        fail("No rows with valid non-empty gene_a and gene_b values.")

    if resolved_mode == "counts":
        if not t_cols or not c_cols:
            fail("Counts mode requires both --treatment_cols and --control_cols.")
        overlap_cols = sorted(set(t_cols) & set(c_cols))
        if overlap_cols:
            fail(f"--treatment_cols and --control_cols must be disjoint; overlapping columns: {overlap_cols}")
        missing = [c for c in (t_cols + c_cols) if c not in cols]
        if missing:
            fail(f"Missing count column(s) in input table: {missing}")
        raw_mat = df[t_cols + c_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        if not np.all(np.isfinite(raw_mat)) or np.any(raw_mat < 0):
            fail("Count columns must contain finite non-negative numbers.")
        sf = deseq_size_factors(raw_mat)
        norm_mat = raw_mat / sf[None, :]
        n_t = len(t_cols)
        t_norm = norm_mat[:, :n_t]
        c_norm = norm_mat[:, n_t:]
        if len(t_cols) == len(c_cols):
            lfc_mat = np.log2((t_norm + args.pseudocount) / (c_norm + args.pseudocount))
            rep_names = [f"rep{i+1}" for i in range(n_t)]
        else:
            c_mean = np.mean(c_norm, axis=1, keepdims=True)
            lfc_mat = np.log2((t_norm + args.pseudocount) / (c_mean + args.pseudocount))
            rep_names = [f"rep{i+1}" for i in range(n_t)]
    else:
        if not l_cols:
            fail("LFC mode requires --lfc_cols.")
        missing = [c for c in l_cols if c not in cols]
        if missing:
            fail(f"Missing LFC column(s) in input table: {missing}")
        lfc_mat = df[l_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        if not np.all(np.isfinite(lfc_mat)):
            fail("LFC columns contain non-finite values.")
        rep_names = list(l_cols)

    ntc_prefixes = tuple(tok.strip().upper() for tok in args.ntc_prefix.split(",") if tok.strip())
    if not ntc_prefixes:
        fail("--ntc_prefix cannot be empty.")

    ga = df[gene_a_col].astype(str).str.strip()
    gb = df[gene_b_col].astype(str).str.strip()
    pids = df[pair_id_col].astype(str).str.strip() if pair_id_col else pd.Series([f"pair_{i+1}" for i in range(len(df))])

    is_a_ntc = ga.map(lambda g: _is_ntc(g, ntc_prefixes)).to_numpy(dtype=bool)
    is_b_ntc = gb.map(lambda g: _is_ntc(g, ntc_prefixes)).to_numpy(dtype=bool)

    ctype = np.where(
        is_a_ntc & is_b_ntc,
        "ntc_ntc",
        np.where(is_a_ntc ^ is_b_ntc, "single_ko", "double_ko"),
    )

    n_ntc_ntc = int(np.sum(ctype == "ntc_ntc"))
    n_single = int(np.sum(ctype == "single_ko"))
    n_double = int(np.sum(ctype == "double_ko"))
    if n_single == 0 or n_double == 0:
        fail(
            f"Dual-guide GI scoring requires single-KO (Gene+NTC) and double-KO (GeneA+GeneB) constructs "
            f"(found ntc_ntc={n_ntc_ntc}, single_ko={n_single}, double_ko={n_double}; check --ntc_prefix)."
        )

    warnings_list: list[str] = []
    # Center each replicate on NTC+NTC median baseline (if available)
    if n_ntc_ntc > 0:
        baseline = np.median(lfc_mat[ctype == "ntc_ntc"], axis=0)
        lfc_centered = lfc_mat - baseline[None, :]
    else:
        baseline = np.zeros(lfc_mat.shape[1], dtype=float)
        lfc_centered = lfc_mat.copy()
        warnings_list.append("No NTC+NTC constructs detected; skipping double-NTC baseline centering.")

    # Estimate per-gene single-KO phenotype per replicate from Gene+NTC / NTC+Gene
    single_pheno: dict[str, np.ndarray] = {}
    single_idx = np.where(ctype == "single_ko")[0]
    single_by_gene: dict[str, list[np.ndarray]] = {}
    for idx in single_idx:
        g = str(gb.iloc[idx]) if is_a_ntc[idx] else str(ga.iloc[idx])
        single_by_gene.setdefault(g, []).append(lfc_centered[idx])
    for g, vecs in single_by_gene.items():
        single_pheno[g] = np.median(np.vstack(vecs), axis=0)

    # Evaluate double-KO constructs where both single-KO phenotypes exist
    dko_idx = np.where(ctype == "double_ko")[0]
    dko_rows: list[dict[str, Any]] = []
    dko_obs_list: list[np.ndarray] = []
    dko_add_list: list[np.ndarray] = []

    for idx in dko_idx:
        g1 = str(ga.iloc[idx])
        g2 = str(gb.iloc[idx])
        if g1 == g2:
            continue
        if g1 not in single_pheno or g2 not in single_pheno:
            continue
        pair_key = "::".join(sorted((g1, g2)))
        f_a = single_pheno[g1]
        f_b = single_pheno[g2]
        f_add = f_a + f_b
        f_obs = lfc_centered[idx]
        dko_obs_list.append(f_obs)
        dko_add_list.append(f_add)
        dko_rows.append(
            {
                "pair_id": str(pids.iloc[idx]),
                "gene_a": g1,
                "gene_b": g2,
                "gene_pair": pair_key,
                "construct_type": "double_ko",
                "single_a_lfc": float(np.mean(f_a)),
                "single_b_lfc": float(np.mean(f_b)),
                "additive_expected": float(np.mean(f_add)),
                "obs_lfc": float(np.mean(f_obs)),
            }
        )

    if not dko_rows:
        fail("No double-KO constructs had matching single-KO (Gene+NTC) measurements for both genes.")

    obs_mat = np.vstack(dko_obs_list)  # (n_dko, n_rep)
    add_mat = np.vstack(dko_add_list)  # (n_dko, n_rep)
    n_rep = obs_mat.shape[1]

    # Fit expected model per replicate (robust quadratic or additive)
    resolved_expected = args.expected_model
    quad_coefs_all: list[np.ndarray] = []
    has_quad_support = (
        len(dko_rows) >= 10
        and all(np.std(add_mat[:, r]) > 1e-6 and len(np.unique(np.round(add_mat[:, r], 5))) >= 4 for r in range(n_rep))
    )
    if resolved_expected == "quadratic" and has_quad_support:
        exp_mat = np.empty_like(obs_mat)
        for r in range(n_rep):
            coef_r = _fit_huber_quadratic(add_mat[:, r], obs_mat[:, r])
            quad_coefs_all.append(coef_r)
            exp_mat[:, r] = coef_r[0] + coef_r[1] * add_mat[:, r] + coef_r[2] * (add_mat[:, r] ** 2)
        quad_coef_mean = np.mean(np.vstack(quad_coefs_all), axis=0)
    else:
        if resolved_expected == "quadratic":
            warnings_list.append("Insufficient distinct additive-sum spread for quadratic fit; falling back to additive expected model.")
            resolved_expected = "additive"
        exp_mat = add_mat.copy()
        quad_coef_mean = None

    gi_mat = obs_mat - exp_mat

    for i, row in enumerate(dko_rows):
        row["expected_lfc"] = float(np.mean(exp_mat[i]))
        row["gi_score"] = float(np.mean(gi_mat[i]))
        row["gi_sd"] = float(np.std(gi_mat[i], ddof=1)) if n_rep > 1 else np.nan
        for r, rname in enumerate(rep_names):
            row[f"gi_{rname}"] = float(gi_mat[i, r])

    construct_df = pd.DataFrame(dko_rows)

    # Aggregate to unordered gene pairs + Empirical-Bayes moderated t-test (Smyth 2004)
    pair_records: list[dict[str, Any]] = []
    sample_vars: list[float] = []
    sample_dfs: list[int] = []

    for pair_key, sub in construct_df.groupby("gene_pair", sort=False):
        n_con = int(len(sub))
        if n_con < args.min_constructs:
            continue
        vals = sub[[f"gi_{rname}" for rname in rep_names]].to_numpy(dtype=float).ravel()
        vals = vals[np.isfinite(vals)]
        n_obs = int(vals.size)
        if n_obs == 0:
            continue
        mean_gi = float(np.mean(vals))
        df_p = max(0, n_obs - 1)
        var_p = float(np.var(vals, ddof=1)) if n_obs > 1 else np.nan
        if np.isfinite(var_p) and df_p > 0:
            sample_vars.append(var_p)
            sample_dfs.append(df_p)
        g_parts = str(pair_key).split("::")
        pair_records.append(
            {
                "gene_pair": str(pair_key),
                "gene_1": g_parts[0],
                "gene_2": g_parts[1] if len(g_parts) > 1 else "",
                "n_constructs": n_con,
                "n_obs": n_obs,
                "single_1_lfc": float(np.mean(single_pheno[g_parts[0]])),
                "single_2_lfc": float(np.mean(single_pheno[g_parts[1]])) if len(g_parts) > 1 else np.nan,
                "obs_lfc": float(sub["obs_lfc"].mean()),
                "expected_lfc": float(sub["expected_lfc"].mean()),
                "mean_gi": mean_gi,
                "sample_var": var_p,
                "df_p": df_p,
            }
        )

    if not pair_records:
        fail("No gene pairs remained after --min_constructs filtering.")

    pair_df = pd.DataFrame(pair_records)
    # Prior variance s0^2 from median of pair-level sample variances (fallback to MAD^2 of mean_gi)
    if sample_vars:
        s0_sq = float(np.median(sample_vars))
        s0_sq = max(s0_sq, 1e-6)
        d0 = 4.0
    else:
        mad_gi = float(np.median(np.abs(pair_df["mean_gi"] - np.median(pair_df["mean_gi"])))) * 1.4826
        s0_sq = max(mad_gi ** 2, 1e-4)
        d0 = 4.0

    mod_t = np.empty(len(pair_df), dtype=float)
    mod_se = np.empty(len(pair_df), dtype=float)
    pvals = np.empty(len(pair_df), dtype=float)

    for i, row in pair_df.iterrows():
        n_obs = int(row["n_obs"])
        df_p = int(row["df_p"])
        v_p = float(row["sample_var"]) if np.isfinite(row["sample_var"]) else s0_sq
        s_tilde_sq = (d0 * s0_sq + df_p * v_p) / (d0 + df_p)
        se_i = math.sqrt(max(s_tilde_sq / max(1, n_obs), 1e-12))
        t_i = float(row["mean_gi"]) / se_i
        p_i = float(max(2.0 * stats.t.sf(abs(t_i), df=d0 + df_p), 1e-300))
        mod_se[i] = se_i
        mod_t[i] = t_i
        pvals[i] = p_i

    pair_df["se_mod"] = mod_se
    pair_df["t_mod"] = mod_t
    pair_df["pvalue"] = pvals
    pair_df["fdr"] = bh_fdr(pvals)

    # Horlbeck GI Z-score (robust MAD standardization across all tested pairs)
    med_gi = float(np.median(pair_df["mean_gi"]))
    mad_gi = float(np.median(np.abs(pair_df["mean_gi"] - med_gi))) * 1.4826
    scale_gi = mad_gi if mad_gi > 1e-8 else max(float(np.std(pair_df["mean_gi"], ddof=1)), 1e-6)
    pair_df["gi_zscore"] = (pair_df["mean_gi"] - med_gi) / scale_gi

    pair_df["classification"] = np.where(
        (pair_df["fdr"] <= args.fdr_alpha) & (pair_df["mean_gi"] <= -args.gi_cutoff),
        "Synthetic Lethal",
        np.where(
            (pair_df["fdr"] <= args.fdr_alpha) & (pair_df["mean_gi"] >= args.gi_cutoff),
            "Buffering",
            "Neutral",
        ),
    )

    pair_df = pair_df.drop(columns=["sample_var", "df_p"]).sort_values(["pvalue", "mean_gi"], ascending=[True, True]).reset_index(drop=True)

    con_tsv = out_dir / "gi_construct_scores.tsv"
    pair_tsv = out_dir / "gi_pair_summary.tsv"
    fig_png = out_dir / "gi_overview.png"

    construct_df.to_csv(con_tsv, sep="\t", index=False)
    pair_df.to_csv(pair_tsv, sep="\t", index=False)

    params_rec = {
        "mode": resolved_mode,
        "expected_model": resolved_expected,
        "ntc_prefix": args.ntc_prefix,
        "pseudocount": args.pseudocount,
        "fdr_alpha": args.fdr_alpha,
        "gi_cutoff": args.gi_cutoff,
        "min_constructs": args.min_constructs,
    }

    write_artifact(
        con_tsv,
        tool="crispr:genetic_interaction",
        title="Combinatorial CRISPR Construct-Level Genetic Interaction Scores",
        skill="crispr-screen-analysis",
        inputs=[args.input],
        parameters=params_rec,
        shape=construct_df.shape,
    )
    write_artifact(
        pair_tsv,
        tool="crispr:genetic_interaction",
        title="Gene-Pair Genetic Interaction & Synthetic Lethality Summary",
        skill="crispr-screen-analysis",
        inputs=[args.input],
        parameters=params_rec,
        shape=pair_df.shape,
    )
    _plot_gi_overview(construct_df, pair_df, quad_coef_mean, resolved_expected, args.fdr_alpha, args.gi_cutoff, fig_png)
    write_artifact(
        fig_png,
        tool="crispr:genetic_interaction",
        title="Combinatorial CRISPR Genetic Interaction Overview",
        skill="crispr-screen-analysis",
        inputs=[args.input],
        parameters=params_rec,
    )

    n_sl = int((pair_df["classification"] == "Synthetic Lethal").sum())
    n_buf = int((pair_df["classification"] == "Buffering").sum())

    top_sl = pair_df[pair_df["classification"] == "Synthetic Lethal"].head(10)[
        ["gene_pair", "mean_gi", "gi_zscore", "pvalue", "fdr", "n_constructs"]
    ].to_dict(orient="records")
    top_buf = pair_df[pair_df["classification"] == "Buffering"].head(10)[
        ["gene_pair", "mean_gi", "gi_zscore", "pvalue", "fdr", "n_constructs"]
    ].to_dict(orient="records")

    emit(
        _clean_json(
            {
                "method": f"Combinatorial CRISPR GI ({resolved_expected} expected model; Horlbeck Cell 2018 / Shen Nat Methods 2017)",
                "input_mode": resolved_mode,
                "n_ntc_ntc_constructs": n_ntc_ntc,
                "n_single_ko_constructs": n_single,
                "n_double_ko_constructs": int(len(construct_df)),
                "n_single_genes_measured": int(len(single_pheno)),
                "n_gene_pairs_tested": int(len(pair_df)),
                "n_synthetic_lethal": n_sl,
                "n_buffering": n_buf,
                "n_neutral": int(len(pair_df) - n_sl - n_buf),
                "prior_variance_s0_sq": s0_sq,
                "quadratic_coefficients": quad_coef_mean.tolist() if quad_coef_mean is not None else None,
                "warnings": warnings_list,
                "top_synthetic_lethal": top_sl,
                "top_buffering": top_buf,
                "outputs": {
                    "construct_scores": str(con_tsv),
                    "pair_summary": str(pair_tsv),
                    "overview_plot": str(fig_png),
                },
            }
        )
    )


if __name__ == "__main__":
    main()
