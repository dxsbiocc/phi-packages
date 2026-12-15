#!/usr/bin/env python3
"""st_compare.py — Multi-sample / cohort-level spatial transcriptomics condition comparison.

Strictly uses biological tissue sections (--sample_col) as the statistical replicate unit
(avoiding spot-level pseudoreplication, per SpatialBenchVisium / AACR 2026 standards):
  1. Replicate-level spatial domain/niche composition shift (logit-transformed Welch t-test + BH FDR).
  2. Domain-stratified pseudobulk differential expression (log2-CPM + empirical-Bayes moderated t-test + BH FDR).
  3. Optional replicate-level spatial adjacency/colocalization shift (per-slide k-NN log2 O/E ratio + Welch t-test).
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import t as student_t
from scipy.stats import ttest_ind

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    bh_fdr,
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    infer_value_semantics,
    load_spatial_adata,
    save_fig,
    sorted_levels,
)

TOOL_NAME = "st_compare.py"


def _empirical_bayes_two_group(
    Y_case: np.ndarray,
    Y_ctrl: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Empirical-Bayes moderated two-sample t-test (limma-style pooled variance shrinkage).

    Y_case: (n_genes, n1), Y_ctrl: (n_genes, n2).
    Returns (log2fc, t_mod, pvalues, df_total_vec).
    """
    Y_case = np.nan_to_num(Y_case, nan=0.0, posinf=0.0, neginf=0.0)
    Y_ctrl = np.nan_to_num(Y_ctrl, nan=0.0, posinf=0.0, neginf=0.0)
    n1 = Y_case.shape[1]
    n2 = Y_ctrl.shape[1]
    df_res = n1 + n2 - 2
    mean1 = np.mean(Y_case, axis=1)
    mean2 = np.mean(Y_ctrl, axis=1)
    log2fc = mean1 - mean2

    ss1 = np.sum((Y_case - mean1[:, None]) ** 2, axis=1)
    ss2 = np.sum((Y_ctrl - mean2[:, None]) ** 2, axis=1)
    s2 = (ss1 + ss2) / max(df_res, 1)

    # Estimate prior variance s0^2 and prior degrees of freedom d0 from log(s2) moments
    pos = np.isfinite(s2) & (s2 > 1e-12)
    if int(pos.sum()) >= 5:
        log_s2 = np.log(s2[pos])
        s0_sq = float(np.exp(np.median(log_s2)))
        var_log_s2 = float(np.var(log_s2, ddof=1))
        # Trigamma approximation: trigamma(df/2) ~ 2/df + 2/df^2
        trig_res = 2.0 / max(df_res, 1) + 2.0 / max(df_res ** 2, 1)
        excess = max(var_log_s2 - trig_res, 0.0)
        if excess < 1e-6:
            d0 = 10.0
        else:
            d0 = float(np.clip(2.0 / excess, 1.0, 20.0))
    else:
        s0_sq = float(np.median(s2[pos])) if np.any(pos) else 1e-4
        d0 = 2.0

    df_tot = df_res + d0
    s2_post = (d0 * s0_sq + df_res * np.where(np.isfinite(s2), s2, s0_sq)) / df_tot
    se = np.sqrt(np.maximum(s2_post, 1e-12) * (1.0 / n1 + 1.0 / n2))
    t_mod = log2fc / se
    pvals = 2.0 * student_t.sf(np.abs(t_mod), df=df_tot)
    return log2fc, t_mod, pvals, np.full_like(t_mod, df_tot, dtype=np.float64)


def _safe_welch_t(x1: np.ndarray, x2: np.ndarray) -> tuple[float, float]:
    """Numerically safe Welch two-sample t-test handling zero-variance edge cases without inf/warnings."""
    x1 = np.asarray(x1, dtype=np.float64)
    x2 = np.asarray(x2, dtype=np.float64)
    x1 = x1[np.isfinite(x1)]
    x2 = x2[np.isfinite(x2)]
    n1, n2 = len(x1), len(x2)
    if n1 < 2 or n2 < 2:
        return 0.0, 1.0
    diff = float(np.mean(x1) - np.mean(x2))
    if abs(diff) < 1e-12:
        return 0.0, 1.0
    v1 = float(np.var(x1, ddof=1))
    v2 = float(np.var(x2, ddof=1))
    se2 = v1 / n1 + v2 / n2
    if se2 < 1e-6:
        t_stat = float(np.clip(diff / np.sqrt(1e-6), -1e4, 1e4))
        df = max(n1 + n2 - 2, 1)
        pval = float(2.0 * student_t.sf(abs(t_stat), df=df))
        return t_stat, pval
    t_stat, pval = ttest_ind(x1, x2, equal_var=False)
    if not (np.isfinite(t_stat) and np.isfinite(pval)):
        return 0.0, 1.0
    return float(t_stat), float(pval)


def _slide_adjacency_log2_oe(coords: np.ndarray, labels: np.ndarray, domains: list[str], k: int = 6) -> dict[tuple[str, str], float]:
    """Compute undirected observed/expected spatial neighbor co-occurrence log2-ratio for a single slide."""
    if coords.ndim != 2 or coords.shape[1] < 2:
        return {}
    finite_m = np.all(np.isfinite(coords), axis=1)
    coords = coords[finite_m]
    labels = labels[finite_m]
    n = len(labels)
    if n < k + 2:
        return {}
    tree = cKDTree(coords)
    _, nn = tree.query(coords, k=min(k + 1, n))
    dom_to_idx = {d: i for i, d in enumerate(domains)}
    n_d = len(domains)
    obs_mat = np.zeros((n_d, n_d), dtype=np.float64)
    lbl_idx = np.array([dom_to_idx.get(str(x), -1) for x in labels], dtype=np.int64)
    # Explicitly exclude self-edges even when duplicate spatial coordinates occur
    src_cell_idx = np.repeat(np.arange(n, dtype=np.int64), nn.shape[1])
    dst_cell_idx = nn.ravel()
    non_self = dst_cell_idx != src_cell_idx
    src_rows = lbl_idx[src_cell_idx[non_self]]
    dst_rows = lbl_idx[dst_cell_idx[non_self]]
    ok = (src_rows >= 0) & (dst_rows >= 0)
    np.add.at(obs_mat, (src_rows[ok], dst_rows[ok]), 1.0)
    # Symmetrize
    obs_sym = 0.5 * (obs_mat + obs_mat.T)
    total_edges = float(np.sum(obs_sym))
    if total_edges <= 0:
        return {}
    # Expected under spatial independence
    counts = np.array([np.sum(lbl_idx == i) for i in range(n_d)], dtype=np.float64)
    props = counts / max(float(np.sum(counts)), 1.0)
    out: dict[tuple[str, str], float] = {}
    for i in range(n_d):
        for j in range(i, n_d):
            if counts[i] == 0 or counts[j] == 0:
                continue
            exp_e = total_edges * props[i] * props[j] * (1.0 if i == j else 2.0)
            obs_e = obs_sym[i, j] if i == j else (obs_sym[i, j] + obs_sym[j, i])
            ratio = (obs_e + 1.0) / (exp_e + 1.0)
            out[(domains[i], domains[j])] = float(np.log2(ratio))
    return out


@click.command()
@click.option("--input", "input_path", required=True, type=click.Path(exists=True), help="Multi-sample spatial .h5ad file.")
@click.option("--output_dir", required=True, type=str, help="Output directory for comparison tables and summary figure.")
@click.option("--sample_col", required=True, type=str, help="Biological tissue section / slide replicate column in obs.")
@click.option("--condition_col", required=True, type=str, help="Experimental condition column in obs.")
@click.option("--group_by", default="domain", show_default=True, type=str, help="Spatial domain / niche / cell_type column in obs.")
@click.option("--case", "case_label", required=True, type=str, help="Case / treatment condition level.")
@click.option("--control", "control_label", required=True, type=str, help="Control / reference condition level.")
@click.option("--min_spots", default=15, show_default=True, type=int, help="Minimum spots per (sample, domain) pseudobulk profile.")
@click.option("--min_replicates", default=2, show_default=True, type=int, help="Minimum slides per condition to run statistical tests.")
@click.option("--min_counts", default=10, show_default=True, type=int, help="Minimum total pseudobulk counts per gene within a domain.")
@click.option("--fdr", "fdr_thresh", default=0.05, show_default=True, type=float, help="BH-FDR significance cutoff.")
@click.option("--log2fc", "lfc_thresh", default=0.5, show_default=True, type=float, help="Absolute log2FC threshold for DEGs.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    sample_col: str,
    condition_col: str,
    group_by: str,
    case_label: str,
    control_label: str,
    min_spots: int,
    min_replicates: int,
    min_counts: int,
    fdr_thresh: float,
    lfc_thresh: float,
) -> None:
    if case_label == control_label:
        raise ValueError("--case and --control must be distinct condition labels.")
    if min_replicates < 2:
        raise ValueError("--min_replicates must be >= 2 to avoid pseudoreplication.")
    if min_spots < 1:
        raise ValueError("--min_spots must be >= 1.")
    if min_counts < 0:
        raise ValueError("--min_counts must be >= 0.")
    if not (0.0 < fdr_thresh <= 1.0):
        raise ValueError("--fdr must be in (0, 1].")
    if lfc_thresh < 0:
        raise ValueError("--log2fc must be >= 0.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    adata, platform = load_spatial_adata(input_path)
    for col in (sample_col, condition_col, group_by):
        if col not in adata.obs.columns:
            raise ValueError(f"Required obs column '{col}' not found in adata.obs.")

    samp_s = adata.obs[sample_col].astype(str).str.strip()
    cond_s = adata.obs[condition_col].astype(str).str.strip()
    dom_s = adata.obs[group_by].astype(str).str.strip()

    keep_cond = cond_s.isin([case_label, control_label]).to_numpy()
    if not np.any(keep_cond):
        raise ValueError(f"No spots matched case='{case_label}' or control='{control_label}' in '{condition_col}'.")
    adata = adata[keep_cond].copy()
    samp_s = samp_s[keep_cond]
    cond_s = cond_s[keep_cond]
    dom_s = dom_s[keep_cond]

    # Validate 1-to-1 sample -> condition mapping
    samp_cond_map: dict[str, str] = {}
    for s_val, c_val in zip(samp_s, cond_s):
        if s_val in samp_cond_map and samp_cond_map[s_val] != c_val:
            raise ValueError(
                f"Sample '{s_val}' spans multiple conditions ('{samp_cond_map[s_val]}' and '{c_val}'). "
                "Each tissue section in --sample_col must belong to exactly one condition."
            )
        samp_cond_map[s_val] = c_val

    case_slides = sorted(s for s, c in samp_cond_map.items() if c == case_label)
    ctrl_slides = sorted(s for s, c in samp_cond_map.items() if c == control_label)
    if len(case_slides) < min_replicates or len(ctrl_slides) < min_replicates:
        raise ValueError(
            f"Need >= {min_replicates} biological slides per condition; found "
            f"{len(case_slides)} '{case_label}' and {len(ctrl_slides)} '{control_label}'."
        )

    domains = sorted_levels(dom_s)
    warnings_list: list[str] = []

    # --- 1. Replicate-level domain composition shift (logit + Welch t-test) ---
    n_dom = len(domains)
    all_slides = case_slides + ctrl_slides
    prop_table = pd.DataFrame(index=all_slides, columns=domains, dtype=np.float64)
    logit_table = pd.DataFrame(index=all_slides, columns=domains, dtype=np.float64)
    for s in all_slides:
        m = (samp_s == s).to_numpy()
        n_tot = int(m.sum())
        for d in domains:
            cnt = int(np.sum(m & (dom_s == d).to_numpy()))
            prop_table.loc[s, d] = cnt / max(float(n_tot), 1.0)
            p_adj = float(np.clip((cnt + 0.5) / (n_tot + 0.5 * max(n_dom, 2)), 1e-6, 1.0 - 1e-6))
            logit_table.loc[s, d] = float(np.log(p_adj / (1.0 - p_adj)))

    comp_rows: list[dict[str, Any]] = []
    for d in domains:
        p_case = prop_table.loc[case_slides, d].to_numpy(dtype=np.float64)
        p_ctrl = prop_table.loc[ctrl_slides, d].to_numpy(dtype=np.float64)
        l_case = logit_table.loc[case_slides, d].to_numpy(dtype=np.float64)
        l_ctrl = logit_table.loc[ctrl_slides, d].to_numpy(dtype=np.float64)
        t_stat, pval = _safe_welch_t(l_case, l_ctrl)
        mean_c = float(np.mean(p_case))
        mean_r = float(np.mean(p_ctrl))
        log2_ratio = float(np.log2((mean_c + 1e-4) / (mean_r + 1e-4)))
        comp_rows.append(
            {
                "domain": d,
                "mean_prop_case": round(mean_c, 5),
                "mean_prop_control": round(mean_r, 5),
                "diff_prop": round(mean_c - mean_r, 5),
                "log2_prop_ratio": round(log2_ratio, 4),
                "welch_t_logit": round(float(t_stat), 4),
                "pvalue": float(pval),
            }
        )
    comp_df = pd.DataFrame(comp_rows)
    comp_df["fdr"] = bh_fdr(comp_df["pvalue"].to_numpy(dtype=np.float64))
    comp_df = comp_df.sort_values("pvalue").reset_index(drop=True)
    comp_tsv = out_dir / "st_domain_composition_da.tsv"
    comp_df.to_csv(comp_tsv, sep="\t", index=False, encoding="utf-8")

    # --- 2. Domain-stratified pseudobulk DE (raw counts -> log2-CPM + EB moderated t-test) ---
    x_sem = infer_value_semantics(adata.X)
    use_counts = "counts" in adata.layers or x_sem == "raw_counts"
    log_scale_factor = 1.0
    if "counts" in adata.layers:
        raw_mat = adata.layers["counts"]
        expr_mode = "layers[counts]"
    elif x_sem == "raw_counts":
        raw_mat = adata.X
        expr_mode = "X(raw_counts)"
    else:
        raw_mat, expr_mode = get_expression_matrix(adata)
        raw_sem = infer_value_semantics(raw_mat)
        log1p_meta = adata.uns.get("log1p", {}) if isinstance(adata.uns, dict) else {}
        log_base = log1p_meta.get("base", None) if isinstance(log1p_meta, dict) else None
        if raw_sem == "log_normalized":
            if log_base is None:
                log_scale_factor = float(1.0 / np.log(2.0))
                scale_note = " (converted natural-log to log2)"
            elif float(log_base) == 10.0:
                log_scale_factor = float(np.log2(10.0))
                scale_note = " (converted log10 to log2)"
            else:
                scale_note = ""
        else:
            scale_note = ""
        warnings_list.append(
            f"Raw counts not detected; pseudobulk DE fell back to per-slide mean of {expr_mode}{scale_note}."
        )

    genes = adata.var_names.astype(str).to_numpy()
    de_chunks: list[pd.DataFrame] = []
    domains_tested_de: list[str] = []

    for d in domains:
        case_vecs: list[np.ndarray] = []
        ctrl_vecs: list[np.ndarray] = []
        for s in case_slides:
            m = ((samp_s == s) & (dom_s == d)).to_numpy()
            if int(m.sum()) >= min_spots:
                sub = raw_mat[m, :]
                vec = np.asarray(sub.sum(axis=0) if use_counts else sub.mean(axis=0)).ravel().astype(np.float64)
                vec = np.nan_to_num(vec, nan=0.0, posinf=0.0, neginf=0.0)
                case_vecs.append(vec)
        for s in ctrl_slides:
            m = ((samp_s == s) & (dom_s == d)).to_numpy()
            if int(m.sum()) >= min_spots:
                sub = raw_mat[m, :]
                vec = np.asarray(sub.sum(axis=0) if use_counts else sub.mean(axis=0)).ravel().astype(np.float64)
                vec = np.nan_to_num(vec, nan=0.0, posinf=0.0, neginf=0.0)
                ctrl_vecs.append(vec)

        if len(case_vecs) < min_replicates or len(ctrl_vecs) < min_replicates:
            continue

        domains_tested_de.append(d)
        M_case = np.column_stack(case_vecs)
        M_ctrl = np.column_stack(ctrl_vecs)

        if use_counts:
            tot_counts = np.sum(M_case, axis=1) + np.sum(M_ctrl, axis=1)
            keep_g = tot_counts >= min_counts
            if not np.any(keep_g):
                continue
            M_case = M_case[keep_g, :]
            M_ctrl = M_ctrl[keep_g, :]
            g_sub = genes[keep_g]
            # Library-size normalize to log2(CPM + 1)
            lib_c = np.maximum(np.sum(M_case, axis=0, keepdims=True), 1.0)
            lib_r = np.maximum(np.sum(M_ctrl, axis=0, keepdims=True), 1.0)
            Y_case = np.log2(M_case / lib_c * 1e6 + 1.0)
            Y_ctrl = np.log2(M_ctrl / lib_r * 1e6 + 1.0)
        else:
            all_v = np.hstack([M_case, M_ctrl])
            keep_g = np.var(all_v, axis=1) > 1e-12
            if not np.any(keep_g):
                continue
            Y_case = M_case[keep_g, :] * log_scale_factor
            Y_ctrl = M_ctrl[keep_g, :] * log_scale_factor
            g_sub = genes[keep_g]

        lfc, t_mod, pvals, _ = _empirical_bayes_two_group(Y_case, Y_ctrl)
        fdrs = bh_fdr(pvals)
        chunk = pd.DataFrame(
            {
                "domain": d,
                "gene": g_sub,
                "n_slides_case": len(case_vecs),
                "n_slides_control": len(ctrl_vecs),
                "mean_case": np.round(np.mean(Y_case, axis=1), 4),
                "mean_control": np.round(np.mean(Y_ctrl, axis=1), 4),
                "log2fc": np.round(lfc, 4),
                "t_moderated": np.round(t_mod, 4),
                "pvalue": pvals,
                "fdr": fdrs,
                "significant": (fdrs < fdr_thresh) & (np.abs(lfc) >= lfc_thresh),
            }
        )
        de_chunks.append(chunk)

    if de_chunks:
        de_df = pd.concat(de_chunks, ignore_index=True).sort_values(["fdr", "pvalue"]).reset_index(drop=True)
    else:
        de_df = pd.DataFrame(
            columns=[
                "domain", "gene", "n_slides_case", "n_slides_control",
                "mean_case", "mean_control", "log2fc", "t_moderated",
                "pvalue", "fdr", "significant",
            ]
        )
        warnings_list.append("No domain met min_spots and min_replicates for pseudobulk DE.")

    de_tsv = out_dir / "st_pseudobulk_de.tsv"
    de_df.to_csv(de_tsv, sep="\t", index=False, encoding="utf-8")

    # --- 3. Optional replicate-level spatial adjacency shift (if obsm['spatial'] exists) ---
    adj_tsv: Path | None = None
    adj_df = pd.DataFrame()
    if "spatial" in adata.obsm:
        coords_all = np.asarray(adata.obsm["spatial"], dtype=np.float64)
        slide_adj: dict[str, dict[tuple[str, str], float]] = {}
        for s in all_slides:
            m = (samp_s == s).to_numpy()
            slide_adj[s] = _slide_adjacency_log2_oe(coords_all[m], dom_s[m].to_numpy(), domains, k=6)
        all_pairs = sorted({pair for dmap in slide_adj.values() for pair in dmap.keys()})
        adj_rows: list[dict[str, Any]] = []
        for pair in all_pairs:
            v_case = np.array([slide_adj[s][pair] for s in case_slides if pair in slide_adj[s]], dtype=np.float64)
            v_ctrl = np.array([slide_adj[s][pair] for s in ctrl_slides if pair in slide_adj[s]], dtype=np.float64)
            if len(v_case) < min_replicates or len(v_ctrl) < min_replicates:
                continue
            t_a, p_a = _safe_welch_t(v_case, v_ctrl)
            adj_rows.append(
                {
                    "domain_a": pair[0],
                    "domain_b": pair[1],
                    "mean_log2_oe_case": round(float(np.mean(v_case)), 4),
                    "mean_log2_oe_control": round(float(np.mean(v_ctrl)), 4),
                    "delta_log2_oe": round(float(np.mean(v_case) - np.mean(v_ctrl)), 4),
                    "welch_t": round(float(t_a), 4),
                    "pvalue": float(p_a),
                }
            )
        if adj_rows:
            adj_df = pd.DataFrame(adj_rows)
            adj_df["fdr"] = bh_fdr(adj_df["pvalue"].to_numpy(dtype=np.float64))
            adj_df = adj_df.sort_values("pvalue").reset_index(drop=True)
            adj_tsv = out_dir / "st_adjacency_shift.tsv"
            adj_df.to_csv(adj_tsv, sep="\t", index=False, encoding="utf-8")

    # --- Publication-grade 2-panel figure ---
    configure_matplotlib()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.6, max(4.6, 0.45 * len(domains) + 1.8)))

    # Panel A: Domain composition shift
    ax0 = axes[0]
    plot_c = comp_df.sort_values("log2_prop_ratio")
    cols_a = ["#cc503e" if v > 0 else "#1d6996" for v in plot_c["log2_prop_ratio"]]
    ax0.barh(plot_c["domain"], plot_c["log2_prop_ratio"], color=cols_a, edgecolor="black", linewidth=0.5)
    ax0.axvline(0, color="#1e293b", linewidth=0.8)
    ax0.set_xlabel(f"log2 Proportion Ratio ({case_label} / {control_label})")
    ax0.set_title("A. Replicate-Level Domain Composition Shift")
    for idx_y, (_, row) in enumerate(plot_c.iterrows()):
        star = "*" if row["fdr"] < fdr_thresh else ""
        lbl = f"FDR={row['fdr']:.2g}{star}"
        x_pos = row["log2_prop_ratio"] + (0.04 if row["log2_prop_ratio"] >= 0 else -0.04)
        ha = "left" if row["log2_prop_ratio"] >= 0 else "right"
        ax0.text(x_pos, idx_y, lbl, va="center", ha=ha, fontsize=8)
    max_abs = max(float(np.max(np.abs(plot_c["log2_prop_ratio"]))), 0.5)
    ax0.set_xlim(-max_abs * 1.45, max_abs * 1.45)

    # Panel B: Domain-stratified DEG counts (Up vs Down)
    ax1 = axes[1]
    dom_order = plot_c["domain"].tolist()
    up_cnts = []
    dn_cnts = []
    for d in dom_order:
        sub_de = de_df[(de_df["domain"] == d) & (de_df["significant"])] if not de_df.empty else pd.DataFrame()
        up_cnts.append(int((sub_de["log2fc"] > 0).sum()) if not sub_de.empty else 0)
        dn_cnts.append(-int((sub_de["log2fc"] < 0).sum()) if not sub_de.empty else 0)
    ax1.barh(dom_order, up_cnts, color="#cc503e", edgecolor="black", linewidth=0.5, label=f"Up in {case_label}")
    ax1.barh(dom_order, dn_cnts, color="#1d6996", edgecolor="black", linewidth=0.5, label=f"Down in {case_label}")
    ax1.axvline(0, color="#1e293b", linewidth=0.8)
    ax1.set_xlabel(f"Significant DEGs (FDR < {fdr_thresh}, |log2FC| >= {lfc_thresh})")
    ax1.set_title("B. Domain-Stratified Pseudobulk DEGs")
    ax1.legend(loc="lower right", frameon=True, fontsize=8.5)

    fig.suptitle(
        f"Multi-Sample Spatial Comparison: {case_label} (n={len(case_slides)}) vs {control_label} (n={len(ctrl_slides)})",
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig_png = save_fig(fig, out_dir / "st_condition_comparison.png")

    tables_out: dict[str, str] = {
        "domain_composition_da": str(comp_tsv),
        "pseudobulk_de": str(de_tsv),
    }
    artifacts_list: list[Any] = [comp_tsv, de_tsv, fig_png]
    if adj_tsv is not None:
        tables_out["adjacency_shift"] = str(adj_tsv)
        artifacts_list.append(adj_tsv)

    n_sig_de = int(de_df["significant"].sum()) if not de_df.empty else 0
    emit(
        {
            "tool": TOOL_NAME,
            "input": str(input_path),
            "platform": platform,
            "expression_mode": expr_mode,
            "sample_col": sample_col,
            "condition_col": condition_col,
            "group_by": group_by,
            "case": case_label,
            "control": control_label,
            "n_slides_case": len(case_slides),
            "n_slides_control": len(ctrl_slides),
            "n_domains_total": len(domains),
            "n_domains_tested_de": len(domains_tested_de),
            "n_significant_degs": n_sig_de,
            "n_significant_domains_da": int((comp_df["fdr"] < fdr_thresh).sum()),
            "n_adjacency_pairs_tested": int(len(adj_df)),
            "top_degs": de_df[de_df["significant"]].head(15).to_dict(orient="records") if n_sig_de > 0 else [],
            "domain_composition": comp_df.to_dict(orient="records"),
            "warnings": warnings_list,
            "tables": tables_out,
            "figures": [fig_png],
        },
        tool=TOOL_NAME,
        input_path=input_path,
        artifacts=artifacts_list,
    )


if __name__ == "__main__":
    main()
