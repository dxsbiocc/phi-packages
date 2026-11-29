#!/usr/bin/env python3
"""rna_batch_correct: Parametric Empirical Bayes ComBat batch correction on
bulk RNA-seq matrices (Johnson et al. 2007), protecting group & covariates.

IMPORTANT: Batch-corrected matrices are continuous log-scale profiles strictly
for PCA, visualization, clustering, WGCNA, pathway scoring, and TME
deconvolution -- NEVER pass them into DESeq2 or edgeR count models (pass
~ batch + condition to those GLMs instead).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from _common import (
    emit,
    fail,
    infer_value_kind,
    read_expression_matrix,
    read_metadata,
    setup_matplotlib,
    to_log2_cpm,
    write_artifact,
)

SKILL = "rnaseq-workflow"


def _parse_covariates(raw: str | None) -> list[str]:
    if not raw:
        return []
    out: list[str] = []
    for tok in str(raw).split(","):
        t = tok.strip()
        if t and t not in out:
            out.append(t)
    return out


def _encode_protected_design(md: pd.DataFrame, group_col: str | None, covariates: list[str]) -> tuple[np.ndarray, list[str]]:
    cols: list[np.ndarray] = []
    names: list[str] = []
    for col in ([group_col] if group_col else []) + covariates:
        if col not in md.columns:
            fail(f"design column not in metadata: {col}")
        s = md[col]
        if col != group_col:
            num = pd.to_numeric(s, errors="coerce")
            if num.notna().all():
                v = num.to_numpy(dtype=float)
                if np.std(v) > 1e-12:
                    cols.append(v - np.mean(v))
                    names.append(col)
                continue
        if s.isna().any():
            fail(f"design column '{col}' contains missing values")
        cats = s.astype(str).str.strip()
        lvls = sorted(cats.unique())
        for lvl in lvls[1:]:
            cols.append((cats == lvl).to_numpy(dtype=float))
            names.append(f"{col}[{lvl}]")
    if not cols:
        return np.zeros((len(md), 0), dtype=float), []
    return np.column_stack(cols), names


def _it_sol(sdat_b: np.ndarray, g_hat: np.ndarray, d_hat: np.ndarray,
            g_bar: float, t2: float, a: float, b: float, conv: float = 1e-4) -> tuple[np.ndarray, np.ndarray]:
    """Empirical Bayes fixed-point posterior solver for ComBat batch parameters."""
    n = float(sdat_b.shape[1])
    g_old = g_hat.copy()
    d_old = d_hat.copy()
    t2_safe = max(float(t2), 1e-8)
    for _ in range(100):
        g_new = (t2_safe * n * g_hat + d_old * g_bar) / np.maximum(t2_safe * n + d_old, 1e-12)
        sum2 = np.sum((sdat_b - g_new[:, None]) ** 2, axis=1)
        d_new = (0.5 * sum2 + b) / max(0.5 * n + a - 1.0, 1e-6)
        change = max(
            float(np.max(np.abs(g_new - g_old) / np.maximum(np.abs(g_old), 1e-8))),
            float(np.max(np.abs(d_new - d_old) / np.maximum(np.abs(d_old), 1e-8))),
        )
        g_old, d_old = g_new, d_new
        if change < conv:
            break
    return g_old, d_old


def combat_adjust(Y: np.ndarray, batches: np.ndarray, bio_design: np.ndarray) -> np.ndarray:
    """Apply parametric Empirical Bayes ComBat on genes x samples matrix Y."""
    uniq = sorted(set(batches.tolist()))
    if len(uniq) < 2:
        return Y.copy()

    n_genes, n_samples = Y.shape
    batch_design = np.zeros((n_samples, len(uniq)), dtype=float)
    batch_idx: list[np.ndarray] = []
    for i, b in enumerate(uniq):
        mask = batches == b
        batch_design[mask, i] = 1.0
        batch_idx.append(np.where(mask)[0])
        if int(mask.sum()) < 2:
            fail(f"batch '{b}' has <2 samples; ComBat requires >=2 samples per batch")

    design = np.hstack([batch_design, bio_design]) if bio_design.shape[1] > 0 else batch_design
    if np.linalg.matrix_rank(design) < design.shape[1]:
        fail("batch and protected group/covariates are collinear/confounded; cannot separate batch from biology")

    row_sd = np.std(Y, axis=1)
    keep = np.isfinite(row_sd) & (row_sd > 1e-10)
    if not keep.any():
        return Y.copy()
    Yk = Y[keep]

    # Step 1: standardize across samples removing batch-weighted grand mean and biological covariates
    B_hat, _, _, _ = np.linalg.lstsq(design, Yk.T, rcond=None)
    n_batches = len(uniq)
    n_per_batch = np.array([len(ix) for ix in batch_idx], dtype=float)
    grand_mean = (n_per_batch / n_samples) @ B_hat[:n_batches, :]  # (G,)
    resid = Yk - (design @ B_hat).T
    var_pooled = np.mean(resid ** 2, axis=1)
    var_pooled = np.where(var_pooled > 1e-12, var_pooled, 1e-12)
    sd_pooled = np.sqrt(var_pooled)

    stand_mean = np.repeat(grand_mean[:, None], n_samples, axis=1)
    if bio_design.shape[1] > 0:
        stand_mean = stand_mean + (bio_design @ B_hat[n_batches:, :]).T
    s_data = (Yk - stand_mean) / sd_pooled[:, None]

    # Step 2: batch location and scale estimates
    gamma_hat = np.zeros((n_batches, Yk.shape[0]), dtype=float)
    delta_hat = np.zeros((n_batches, Yk.shape[0]), dtype=float)
    for i, ix in enumerate(batch_idx):
        sub = s_data[:, ix]
        gamma_hat[i] = np.mean(sub, axis=1)
        delta_hat[i] = np.var(sub, axis=1, ddof=1)
        delta_hat[i] = np.where(delta_hat[i] > 1e-8, delta_hat[i], 1e-8)

    # Step 3: parametric Empirical Bayes shrinkage per batch
    gamma_star = np.zeros_like(gamma_hat)
    delta_star = np.zeros_like(delta_hat)
    for i, ix in enumerate(batch_idx):
        g_bar = float(np.mean(gamma_hat[i]))
        t2 = float(np.var(gamma_hat[i], ddof=1)) if len(gamma_hat[i]) > 1 else 1e-6
        m = float(np.mean(delta_hat[i]))
        s2 = float(np.var(delta_hat[i], ddof=1)) if len(delta_hat[i]) > 1 else 1e-6
        a_prior = (2.0 * s2 + m ** 2) / max(s2, 1e-8)
        b_prior = (m * s2 + m ** 3) / max(s2, 1e-8)
        gamma_star[i], delta_star[i] = _it_sol(
            s_data[:, ix], gamma_hat[i], delta_hat[i], g_bar, t2, a_prior, b_prior
        )

    # Step 4: adjust standardized data and restore biological mean + residual scale
    bayes_data = s_data.copy()
    for i, ix in enumerate(batch_idx):
        ds = np.sqrt(np.maximum(delta_star[i], 1e-8))[:, None]
        bayes_data[:, ix] = (s_data[:, ix] - gamma_star[i][:, None]) / ds
    corrected_k = bayes_data * sd_pooled[:, None] + stand_mean

    out = Y.copy()
    out[keep] = corrected_k
    return out


def _r2_factor(scores: np.ndarray, labels: np.ndarray) -> float:
    """Mean variance-explained R^2 of a categorical factor on a 1D PC score vector."""
    y = scores.astype(float)
    sst = float(np.sum((y - np.mean(y)) ** 2))
    if sst <= 1e-12:
        return 0.0
    sse = 0.0
    for lvl in set(labels.tolist()):
        sub = y[labels == lvl]
        if len(sub) > 0:
            sse += float(np.sum((sub - np.mean(sub)) ** 2))
    return float(max(0.0, min(1.0, 1.0 - sse / sst)))


def _pca_batch_metrics(Y: np.ndarray, batches: np.ndarray, groups: np.ndarray | None) -> tuple[np.ndarray, np.ndarray, dict]:
    centered = Y - Y.mean(axis=1, keepdims=True)
    # Use top-2000 most variable features for clean PCA diagnostics
    n_top = min(2000, centered.shape[0])
    top_idx = np.argsort(np.var(centered, axis=1))[::-1][:n_top]
    X = centered[top_idx].T  # samples x genes
    U, s, _ = np.linalg.svd(X, full_matrices=False)
    pcs = U * s
    var_exp = (s ** 2) / max(float(np.sum(s ** 2)), 1e-12)
    k = min(5, pcs.shape[1])
    w = var_exp[:k] / max(float(np.sum(var_exp[:k])), 1e-12)
    r2_batch_pcs = [_r2_factor(pcs[:, j], batches) for j in range(k)]
    r2_batch_weighted = float(np.sum(w * np.array(r2_batch_pcs)))
    metrics = {
        "pc1_var_explained": float(var_exp[0]) if len(var_exp) > 0 else 0.0,
        "pc2_var_explained": float(var_exp[1]) if len(var_exp) > 1 else 0.0,
        "pc1_batch_r2": float(r2_batch_pcs[0]) if r2_batch_pcs else 0.0,
        "pc1_5_weighted_batch_r2": r2_batch_weighted,
    }
    if groups is not None and len(set(groups.tolist())) >= 2:
        r2_grp_pcs = [_r2_factor(pcs[:, j], groups) for j in range(k)]
        metrics["pc1_group_r2"] = float(r2_grp_pcs[0]) if r2_grp_pcs else 0.0
        metrics["pc1_5_weighted_group_r2"] = float(np.sum(w * np.array(r2_grp_pcs)))
    return pcs, var_exp, metrics


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--batch_col", required=True)
    ap.add_argument("--group_col", default=None)
    ap.add_argument("--covariates", default=None)
    ap.add_argument("--sample_col", default=None)
    ap.add_argument("--input_scale", choices=["auto", "counts", "log"], default="auto")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    mat = read_expression_matrix(args.input)
    samples = list(mat.columns)
    md = read_metadata(args.metadata, samples=samples, sample_col=args.sample_col)
    if args.batch_col not in md.columns:
        fail(f"batch_col '{args.batch_col}' not in metadata")

    if args.input_scale == "auto":
        kind = infer_value_kind(mat)
    elif args.input_scale == "counts":
        kind = "raw_counts"
    else:
        kind = "log_normalized"
    log_df = to_log2_cpm(mat, value_kind=kind)

    batches = md[args.batch_col].astype(str).str.strip().to_numpy()
    covariates = _parse_covariates(args.covariates)
    bio_design, bio_cols = _encode_protected_design(md, args.group_col, covariates)
    groups_arr = md[args.group_col].astype(str).str.strip().to_numpy() if args.group_col else None

    Y_before = log_df.to_numpy(dtype=float)
    pcs_before, var_before, m_before = _pca_batch_metrics(Y_before, batches, groups_arr)
    Y_after = combat_adjust(Y_before, batches, bio_design)
    pcs_after, var_after, m_after = _pca_batch_metrics(Y_after, batches, groups_arr)

    corr_df = pd.DataFrame(Y_after, index=log_df.index, columns=samples)
    corr_df.index.name = log_df.index.name or "gene"

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    corr_path = out / "batch_corrected_log_expr.tsv"
    metrics_path = out / "batch_variance_metrics.tsv"
    fig_path = out / "batch_pca_before_after.png"

    corr_df.round(5).to_csv(corr_path, sep="\t")
    metrics_rows = [
        {"stage": "before", **m_before},
        {"stage": "after_combat", **m_after},
    ]
    metrics_df = pd.DataFrame(metrics_rows)
    metrics_df.to_csv(metrics_path, sep="\t", index=False)

    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    uniq_b = sorted(set(batches.tolist()))
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(uniq_b), 2)))
    markers = ["o", "^", "s", "D", "v", "P"]
    uniq_g = sorted(set(groups_arr.tolist())) if groups_arr is not None else ["all"]

    for ax, pcs, ve, title in [
        (axes[0], pcs_before, var_before, f"Before ComBat (PC1 batch R2={m_before['pc1_batch_r2']:.2f})"),
        (axes[1], pcs_after, var_after, f"After ComBat (PC1 batch R2={m_after['pc1_batch_r2']:.2f})"),
    ]:
        for bi, b in enumerate(uniq_b):
            for gi, g in enumerate(uniq_g):
                mask = batches == b if groups_arr is None else (batches == b) & (groups_arr == g)
                if not mask.any():
                    continue
                lbl = b if groups_arr is None else f"{b} | {g}"
                ax.scatter(
                    pcs[mask, 0], pcs[mask, 1],
                    color=colors[bi], marker=markers[gi % len(markers)],
                    s=55, alpha=0.9, edgecolor="white", linewidth=0.5, label=lbl,
                )
        ax.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)")
        ax.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)" if len(ve) > 1 else "PC2")
        ax.set_title(title)
        ax.grid(alpha=0.25, linestyle="--")
    axes[1].legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)

    params = {
        "batch_col": args.batch_col,
        "group_col": args.group_col,
        "covariates": covariates,
        "inferred_input_kind": kind,
        "method": "combat_parametric_eb",
    }
    sc_ctx = {
        "valueSemantics": "log_transformed",
        "sampleIds": samples,
        "note": "Continuous ComBat log-expression for PCA/WGCNA/GSVA/TME only; do NOT feed into DESeq2/edgeR count models.",
    }
    artifacts = [
        write_artifact(corr_path, "rna_batch_correct", "ComBat batch-corrected log expression matrix",
                       skill=SKILL, inputs=[args.input, args.metadata], parameters=params,
                       shape=corr_df.shape, scientific_context=sc_ctx),
        write_artifact(metrics_path, "rna_batch_correct", "PC1-5 batch vs group variance explained before/after",
                       skill=SKILL, inputs=[args.input, args.metadata], parameters=params,
                       shape=metrics_df.shape),
        write_artifact(fig_path, "rna_batch_correct", "PCA before vs after ComBat batch correction",
                       skill=SKILL, inputs=[args.input, args.metadata], parameters=params),
    ]

    emit({
        "tool": "rna_batch_correct",
        "method": "combat_parametric_eb",
        "inferred_input_kind": kind,
        "n_genes": int(corr_df.shape[0]),
        "n_samples": int(len(samples)),
        "batches": {b: int((batches == b).sum()) for b in uniq_b},
        "protected_design_columns": bio_cols,
        "metrics_before": m_before,
        "metrics_after": m_after,
        "warning_count_model": "Use corrected log expression for visualization/PCA/WGCNA/pathway_score/TME only; pass raw counts with ~ batch + condition to DESeq2/edgeR.",
        "outputs": {
            "batch_corrected_log_expr": str(corr_path),
            "batch_variance_metrics": str(metrics_path),
            "batch_pca_before_after": str(fig_path),
        },
        "scientificContext": {str(corr_path): sc_ctx},
        "artifacts": artifacts,
    })


if __name__ == "__main__":
    main()
