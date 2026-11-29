"""Shared utilities for quantitative MS proteomics tools (prot_*)."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


CONTAM_PREFIXES = ("CON__", "REV__", "DECOY_", "CONTAM_")
META_FLAG_COLS = {
    "potential contaminant": "+",
    "reverse": "+",
    "only identified by site": "+",
}
KNOWN_ID_COLS = [
    "protein_id",
    "protein",
    "protein.group",
    "majority protein ids",
    "protein ids",
    "genes",
    "gene",
    "site_id",
    "ptm_id",
    "id",
]


def emit(payload: dict[str, Any]) -> None:
    print(json.dumps(payload, indent=2, ensure_ascii=False))


def fail(message: str, code: int = 1) -> None:
    emit({"error": message})
    sys.exit(code)


def info(message: str) -> None:
    print(f"[proteomics] {message}", file=sys.stderr)


def read_table(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        fail(f"file not found: {path}")
    sep = "," if path.lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, low_memory=False)


def detect_format_and_columns(
    df: pd.DataFrame, id_col: str | None = None
) -> dict[str, Any]:
    """Identify export format (MaxQuant / DIA-NN / FragPipe / generic), ID col, and sample cols."""
    cols = list(df.columns)
    lower_map = {c.lower(): c for c in cols}

    # Detect format
    lfq_cols = [c for c in cols if c.lower().startswith("lfq intensity ")]
    maxlfq_cols = [c for c in cols if c.lower().endswith(" maxlfq intensity")]
    if lfq_cols or "majority protein ids" in lower_map:
        fmt = "maxquant"
    elif "protein.group" in lower_map or "protein.ids" in lower_map:
        fmt = "diann"
    elif maxlfq_cols or "combined total spectral count" in lower_map:
        fmt = "fragpipe"
    else:
        fmt = "generic"

    # Choose ID column
    chosen_id = id_col
    if chosen_id is not None:
        if chosen_id not in df.columns:
            fail(f"id_col '{chosen_id}' not found in columns: {', '.join(cols[:15])}")
    else:
        for cand in KNOWN_ID_COLS:
            if cand in lower_map:
                chosen_id = lower_map[cand]
                break
        if chosen_id is None:
            chosen_id = cols[0]

    # Choose quantitative sample columns
    non_sample_lower = {
        chosen_id.lower(),
        "protein",
        "protein.group",
        "protein.ids",
        "protein.names",
        "genes",
        "gene",
        "first.protein.description",
        "majority protein ids",
        "protein ids",
        "gene names",
        "fasta headers",
        "potential contaminant",
        "reverse",
        "only identified by site",
        "peptides",
        "razor + unique peptides",
        "unique peptides",
        "sequence coverage [%]",
        "mol. weight [kda]",
        "q-value",
        "score",
        "protein_id",
        "site_id",
        "ptm_id",
        "residue",
        "position",
        "motif",
    }
    if fmt == "maxquant" and lfq_cols:
        sample_cols = lfq_cols
    elif fmt == "fragpipe" and maxlfq_cols:
        sample_cols = maxlfq_cols
    else:
        sample_cols = []
        for c in cols:
            if c == chosen_id or c.lower() in non_sample_lower:
                continue
            if pd.api.types.is_numeric_dtype(df[c]):
                sample_cols.append(c)
            else:
                coerced = pd.to_numeric(df[c], errors="coerce")
                if coerced.notna().mean() >= 0.5 and coerced.notna().sum() > 0:
                    sample_cols.append(c)

    return {
        "format": fmt,
        "id_col": chosen_id,
        "sample_cols": sample_cols,
    }


def contaminant_mask(df: pd.DataFrame, id_col: str) -> np.ndarray:
    """Boolean mask of contaminant / reverse / decoy / only-identified-by-site rows."""
    mask = np.zeros(len(df), dtype=bool)
    ids = df[id_col].astype(str).str.strip()
    for prefix in CONTAM_PREFIXES:
        mask |= ids.str.upper().str.startswith(prefix).to_numpy()
    for col in df.columns:
        cl = col.lower().strip()
        if cl in META_FLAG_COLS:
            flag_val = META_FLAG_COLS[cl]
            mask |= (df[col].astype(str).str.strip() == flag_val).to_numpy()
    return mask


def infer_scale(mat: pd.DataFrame) -> dict[str, Any]:
    """Infer whether quantitative values are raw linear intensities or already log2-transformed."""
    vals = mat.to_numpy(dtype=float)
    finite = vals[np.isfinite(vals)]
    if len(finite) == 0:
        return {"scale": "empty", "min": None, "median": None, "p95": None, "max": None}
    q50 = float(np.median(finite))
    q95 = float(np.percentile(finite, 95))
    vmin = float(np.min(finite))
    vmax = float(np.max(finite))
    has_neg = vmin < 0
    if not has_neg and (q95 > 50.0 or vmax > 100.0):
        scale = "raw_intensity"
    else:
        scale = "log2_intensity"
    return {
        "scale": scale,
        "min": round(vmin, 4),
        "median": round(q50, 4),
        "p95": round(q95, 4),
        "max": round(vmax, 4),
    }


def load_metadata(
    path: str, sample_col: str | None = None
) -> tuple[pd.DataFrame, str]:
    meta = read_table(path)
    scol = sample_col or meta.columns[0]
    if scol not in meta.columns:
        fail(f"sample_col '{scol}' not found in metadata columns: {', '.join(meta.columns)}")
    meta[scol] = meta[scol].astype(str).str.strip()
    return meta, scol


def check_collinearity(meta: pd.DataFrame, group_col: str, batch_col: str | None) -> dict[str, Any]:
    if not batch_col or batch_col not in meta.columns or group_col not in meta.columns:
        return {"checked": False, "confounded": False}
    ct = pd.crosstab(meta[group_col].astype(str), meta[batch_col].astype(str))
    # Perfectly confounded if every batch contains at most 1 condition or every condition is in 1 batch.
    batches_pure = bool((ct.gt(0).sum(axis=0) <= 1).all())
    groups_pure = bool((ct.gt(0).sum(axis=1) <= 1).all())
    confounded = batches_pure or groups_pure
    return {
        "checked": True,
        "batch_col": batch_col,
        "group_col": group_col,
        "confounded": confounded,
        "cross_tab": {
            str(g): {str(b): int(ct.loc[g, b]) for b in ct.columns}
            for g in ct.index
        },
    }


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs cleanly."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    n = int(valid.sum())
    if n == 0:
        return out
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(n, dtype=float)
    res[order] = adj
    out[valid] = res
    return out


def moderated_t_test(
    x_case: np.ndarray, x_ctrl: np.ndarray
) -> dict[str, Any]:
    """Empirical-Bayes moderated two-sample t-test (Smyth 2004 limma-style shrinkage).

    Computes per-feature pooled residual variance s2 and df = n1 + n2 - 2,
    estimates prior degrees of freedom d0 and prior variance s0^2 from the
    distribution of log(s2) via method of moments (trigamma / digamma), and
    returns moderated t-statistics, p-values, and BH FDR.
    """
    from scipy.special import digamma, polygamma

    n_feat = x_case.shape[0]
    n1 = np.sum(np.isfinite(x_case), axis=1)
    n2 = np.sum(np.isfinite(x_ctrl), axis=1)
    mean1 = np.nanmean(x_case, axis=1)
    mean2 = np.nanmean(x_ctrl, axis=1)
    log2fc = mean1 - mean2

    ss1 = np.nansum((x_case - mean1[:, None]) ** 2, axis=1)
    ss2 = np.nansum((x_ctrl - mean2[:, None]) ** 2, axis=1)
    df = (n1 + n2 - 2).astype(float)
    valid = (n1 >= 2) & (n2 >= 2) & (df >= 2)
    s2 = np.full(n_feat, np.nan, dtype=float)
    s2[valid] = (ss1[valid] + ss2[valid]) / df[valid]
    pos = valid & np.isfinite(s2) & (s2 > 1e-12)

    d0 = 0.0
    s0_sq = float(np.nanmedian(s2[pos])) if pos.sum() > 0 else 1.0
    shrunk = False

    if int(pos.sum()) >= 10:
        z = np.log(s2[pos])
        df_pos = df[pos]
        e_z = z - digamma(df_pos / 2.0) + np.log(df_pos / 2.0)
        mean_e = float(np.mean(e_z))
        # Empirical variance of e_z minus expected trigamma(df/2)
        var_e = float(np.var(e_z, ddof=1)) - float(np.mean(polygamma(1, df_pos / 2.0)))
        if var_e > 1e-6:
            # Invert trigamma(d0/2) = var_e via Newton's method
            y = max(0.5, 1.0 / var_e)
            for _ in range(30):
                f_val = float(polygamma(1, y)) - var_e
                f_der = float(polygamma(2, y))
                if abs(f_der) < 1e-12:
                    break
                step = f_val / f_der
                y = max(1e-3, y - step)
                if abs(step) < 1e-7:
                    break
            d0 = min(float(2.0 * y), 1e4)
            s0_sq = float(np.exp(mean_e + digamma(d0 / 2.0) - np.log(d0 / 2.0)))
            shrunk = True
        else:
            # Extremely homogeneous variances -> strong moderation toward s0_sq
            d0 = 100.0
            s0_sq = float(np.exp(mean_e))
            shrunk = True

    s2_post = np.full(n_feat, np.nan, dtype=float)
    df_total = df + d0
    if shrunk:
        s2_post[valid] = (d0 * s0_sq + df[valid] * np.nan_to_num(s2[valid], nan=s0_sq)) / df_total[valid]
    else:
        s2_post[valid] = s2[valid]

    se = np.sqrt(s2_post * (1.0 / np.maximum(n1, 1) + 1.0 / np.maximum(n2, 1)))
    t_stat = np.full(n_feat, np.nan, dtype=float)
    ok = valid & np.isfinite(se) & (se > 0)
    t_stat[ok] = log2fc[ok] / se[ok]
    pvals = np.full(n_feat, np.nan, dtype=float)
    pvals[ok] = 2.0 * stats.t.sf(np.abs(t_stat[ok]), df=df_total[ok])
    padj = bh_fdr(pvals)

    return {
        "log2fc": log2fc,
        "mean_case": mean1,
        "mean_control": mean2,
        "ave_expr": 0.5 * (mean1 + mean2),
        "stat": t_stat,
        "pvalue": pvals,
        "padj": padj,
        "d0": round(float(d0), 4),
        "s0": round(float(math.sqrt(max(s0_sq, 0.0))), 4),
        "shrunk": shrunk,
    }


def _ebayes_shrink_variance(s2: np.ndarray, df: np.ndarray) -> tuple[float, float, bool]:
    """Estimate Smyth (2004) empirical-Bayes prior (d0, s0_sq) from residual variances."""
    from scipy.special import digamma, polygamma

    pos = np.isfinite(s2) & np.isfinite(df) & (df > 0) & (s2 > 1e-12)
    s0_sq = float(np.nanmedian(s2[pos])) if pos.sum() > 0 else 1.0
    if int(pos.sum()) < 10:
        return 0.0, s0_sq, False

    z = np.log(s2[pos])
    df_pos = df[pos]
    e_z = z - digamma(df_pos / 2.0) + np.log(df_pos / 2.0)
    mean_e = float(np.mean(e_z))
    var_e = float(np.var(e_z, ddof=1)) - float(np.mean(polygamma(1, df_pos / 2.0)))
    if var_e > 1e-6:
        y = max(0.5, 1.0 / var_e)
        for _ in range(30):
            f_val = float(polygamma(1, y)) - var_e
            f_der = float(polygamma(2, y))
            if abs(f_der) < 1e-12:
                break
            step = f_val / f_der
            y = max(1e-3, y - step)
            if abs(step) < 1e-7:
                break
        d0 = min(float(2.0 * y), 1e4)
        s0_sq = float(np.exp(mean_e + digamma(d0 / 2.0) - np.log(d0 / 2.0)))
        return d0, s0_sq, True

    d0 = 100.0
    s0_sq = float(np.exp(mean_e))
    return d0, s0_sq, True


def parse_covariates_arg(raw: str | list[str] | None) -> list[str]:
    """Parse comma-separated or repeated --covariates values into unique column names."""
    if not raw:
        return []
    items = raw if isinstance(raw, list) else [raw]
    out: list[str] = []
    for item in items:
        for tok in str(item).split(","):
            t = tok.strip()
            if t and t not in out:
                out.append(t)
    return out


def _encode_covariate_columns(meta_sub: pd.DataFrame, covariates: list[str]) -> tuple[np.ndarray, list[str]]:
    """Encode numeric and categorical covariates into design-matrix columns (without intercept)."""
    cols: list[np.ndarray] = []
    names: list[str] = []
    for cov in covariates:
        if cov not in meta_sub.columns:
            fail(f"covariate '{cov}' not found in metadata columns: {', '.join(meta_sub.columns)}")
        series = meta_sub[cov]
        num = pd.to_numeric(series, errors="coerce")
        if num.notna().all():
            vals = num.to_numpy(dtype=float)
            if np.std(vals) > 1e-12:
                cols.append(vals - np.mean(vals))
                names.append(cov)
            continue
        if series.isna().any():
            fail(f"covariate '{cov}' contains missing values across selected samples")
        cats = series.astype(str).str.strip()
        levels = sorted(cats.unique())
        if len(levels) < 2:
            continue
        for lvl in levels[1:]:
            cols.append((cats == lvl).to_numpy(dtype=float))
            names.append(f"{cov}[{lvl}]")
    if not cols:
        return np.zeros((len(meta_sub), 0), dtype=float), []
    return np.column_stack(cols), names


def combat_batch_correct(
    mat: pd.DataFrame,
    batch: pd.Series,
    mod_df: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Parametric Empirical Bayes ComBat batch correction (Johnson et al., 2007).

    Operates on log2-scale feature x sample matrices while preserving original NaNs.
    When `mod_df` is supplied, protects biological covariates / condition columns
    if the design matrix is full rank alongside batch indicators.
    """
    b_series = batch.reindex(mat.columns)
    if b_series.isna().any():
        missing = [str(s) for s in mat.columns[b_series.isna()]]
        fail(f"batch values missing for samples: {', '.join(missing[:10])}")
    b_vals = b_series.astype(str).str.strip()
    batches = sorted(b_vals.unique())
    if len(batches) < 2:
        return mat.copy(), {"applied": False, "reason": "fewer than 2 batches detected", "n_batches": len(batches)}

    batch_design = np.column_stack([(b_vals == b).to_numpy(dtype=float) for b in batches])
    batch_counts = batch_design.sum(axis=0)
    mod_mat = np.zeros((mat.shape[1], 0), dtype=float)
    protected_cols: list[str] = []
    if mod_df is not None and mod_df.shape[1] > 0:
        mod_aligned = mod_df.reindex(mat.columns)
        mod_mat, protected_cols = _encode_covariate_columns(mod_aligned, list(mod_aligned.columns))

    full_design = np.hstack([batch_design, mod_mat]) if mod_mat.shape[1] > 0 else batch_design
    if mod_mat.shape[1] > 0 and np.linalg.matrix_rank(full_design) < full_design.shape[1]:
        fail(
            "batch is confounded (collinear) with protected design columns "
            f"({', '.join(protected_cols)}); cannot run ComBat with condition protection"
        )

    Y = mat.to_numpy(dtype=float)
    n_feat, n_samp = Y.shape
    n_batch = len(batches)
    batch_idx = [np.where(b_vals.to_numpy() == b)[0] for b in batches]

    # Step 1: Fit grand mean + covariates + batch effects and standardize per feature
    B_hat = np.zeros((full_design.shape[1], n_feat), dtype=float)
    has_nan = bool(np.isnan(Y).any())
    if not has_nan:
        B_hat, _, _, _ = np.linalg.lstsq(full_design, Y.T, rcond=None)
    else:
        for g in range(n_feat):
            obs = np.isfinite(Y[g])
            if obs.sum() > full_design.shape[1]:
                coef, _, _, _ = np.linalg.lstsq(full_design[obs], Y[g, obs], rcond=None)
                B_hat[:, g] = coef

    grand_mean = (batch_counts / float(n_samp)) @ B_hat[:n_batch, :]  # (n_feat,)
    mod_effect = (mod_mat @ B_hat[n_batch:, :]).T if mod_mat.shape[1] > 0 else np.zeros_like(Y)
    stand_mean = grand_mean[:, None] + mod_effect

    resid = Y - (full_design @ B_hat).T
    var_pooled = np.nanmean(resid ** 2, axis=1)
    sd_pooled = np.sqrt(np.maximum(var_pooled, 1e-12))

    # Avoid zeroing constant features
    const_mask = var_pooled <= 1e-12
    Z = np.where(np.isfinite(Y), (Y - stand_mean) / sd_pooled[:, None], np.nan)

    # Step 2: Estimate batch location (gamma_hat) and scale (delta_hat)
    gamma_hat = np.zeros((n_batch, n_feat), dtype=float)
    delta_hat = np.ones((n_batch, n_feat), dtype=float)
    for i, idx in enumerate(batch_idx):
        Zb = Z[:, idx]
        with np.errstate(invalid="ignore"):
            g_b = np.nanmean(Zb, axis=1)
            gamma_hat[i] = np.where(np.isfinite(g_b), g_b, 0.0)
            if len(idx) >= 2:
                d_b = np.nanvar(Zb, axis=1, ddof=1)
                delta_hat[i] = np.where(np.isfinite(d_b) & (d_b > 1e-6), d_b, 1.0)

    # Step 3: Empirical-Bayes shrinkage (parametric) per batch
    gamma_star = np.zeros_like(gamma_hat)
    delta_star = np.ones_like(delta_hat)
    for i, idx in enumerate(batch_idx):
        g_bar = float(np.mean(gamma_hat[i]))
        t2 = float(np.var(gamma_hat[i], ddof=1)) if n_feat > 1 else 1.0
        t2 = max(t2, 1e-6)
        if len(idx) < 2:
            # Singleton batch: mean-only EB location shrinkage
            n_b = np.sum(np.isfinite(Z[:, idx]), axis=1)
            gamma_star[i] = (t2 * n_b * gamma_hat[i] + g_bar) / np.maximum(t2 * n_b + 1.0, 1e-12)
            delta_star[i] = 1.0
            continue

        d_vals = delta_hat[i]
        m = float(np.mean(d_vals))
        s2 = float(np.var(d_vals, ddof=1)) if n_feat > 1 else 1.0
        s2 = max(s2, 1e-6)
        a_prior = (2.0 * s2 + m ** 2) / s2
        b_prior = (m * s2 + m ** 3) / s2

        Zb = Z[:, idx]
        n_b = np.sum(np.isfinite(Zb), axis=1).astype(float)
        g_old = gamma_hat[i].copy()
        d_old = delta_hat[i].copy()
        for _ in range(50):
            g_new = (t2 * n_b * gamma_hat[i] + d_old * g_bar) / np.maximum(t2 * n_b + d_old, 1e-12)
            diff_sq = np.nansum((Zb - g_new[:, None]) ** 2, axis=1)
            d_new = np.maximum((0.5 * diff_sq + b_prior) / np.maximum(0.5 * n_b + a_prior - 1.0, 1e-6), 1e-6)
            chg = max(
                float(np.max(np.abs(g_new - g_old) / np.maximum(np.abs(g_old), 1e-6))),
                float(np.max(np.abs(d_new - d_old) / np.maximum(np.abs(d_old), 1e-6))),
            )
            g_old, d_old = g_new, d_new
            if chg < 1e-4:
                break
        gamma_star[i] = g_old
        delta_star[i] = d_old

    # Step 4: Reconstruct batch-adjusted matrix
    Z_adj = Z.copy()
    for i, idx in enumerate(batch_idx):
        denom = np.sqrt(np.maximum(delta_star[i], 1e-8))[:, None]
        Z_adj[:, idx] = (Z[:, idx] - gamma_star[i][:, None]) / denom
    Y_adj = np.where(np.isfinite(Y), Z_adj * sd_pooled[:, None] + stand_mean, np.nan)
    if np.any(const_mask):
        Y_adj[const_mask] = Y[const_mask]

    out_df = pd.DataFrame(Y_adj, index=mat.index, columns=mat.columns)
    return out_df, {
        "applied": True,
        "method": "combat",
        "n_batches": n_batch,
        "batches": {b: int(len(idx)) for b, idx in zip(batches, batch_idx)},
        "protected_covariates": protected_cols,
    }


def moderated_linear_model(
    mat: pd.DataFrame,
    meta_aligned: pd.DataFrame,
    group_col: str,
    case: str,
    control: str,
    covariates: list[str] | None = None,
    paired_col: str | None = None,
) -> dict[str, Any]:
    """Empirical-Bayes moderated linear model supporting covariates & paired samples."""
    cov_list = covariates or []
    sub_meta = meta_aligned.loc[meta_aligned[group_col].astype(str).isin([case, control])].copy()
    n_pairs = 0

    if paired_col:
        if paired_col not in sub_meta.columns:
            fail(f"paired_col '{paired_col}' not found in metadata columns: {', '.join(sub_meta.columns)}")
        sub_meta[paired_col] = sub_meta[paired_col].astype(str).str.strip()
        paired_subjects = []
        for subj, grp in sub_meta.groupby(paired_col):
            conds = set(grp[group_col].astype(str))
            if case in conds and control in conds:
                paired_subjects.append(subj)
        if len(paired_subjects) < 2:
            fail(
                f"paired_col '{paired_col}' has fewer than 2 complete {case}/{control} pairs "
                f"(found {len(paired_subjects)})"
            )
        sub_meta = sub_meta[sub_meta[paired_col].isin(paired_subjects)].copy()
        n_pairs = len(paired_subjects)

    samples = list(sub_meta.index)
    case_cols = [s for s in samples if str(sub_meta.loc[s, group_col]) == case]
    ctrl_cols = [s for s in samples if str(sub_meta.loc[s, group_col]) == control]
    if len(case_cols) < 2 or len(ctrl_cols) < 2:
        fail(f"need >= 2 samples per group after alignment; found {len(case_cols)} {case}, {len(ctrl_cols)} {control}")

    is_case = (sub_meta[group_col].astype(str) == case).to_numpy(dtype=float)
    design_parts = [np.ones(len(samples), dtype=float), is_case]
    design_names = ["intercept", f"{group_col}[{case}]"]

    if cov_list:
        cov_mat, cov_names = _encode_covariate_columns(sub_meta, cov_list)
        if cov_mat.shape[1] > 0:
            design_parts.append(cov_mat)
            design_names.extend(cov_names)

    if paired_col:
        subj_vals = sub_meta[paired_col].astype(str)
        subj_levels = sorted(subj_vals.unique())
        for subj in subj_levels[1:]:
            design_parts.append((subj_vals == subj).to_numpy(dtype=float))
            design_names.append(f"{paired_col}[{subj}]")

    X = np.column_stack(design_parts)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        fail(
            "linear model design matrix is rank-deficient (collinear covariates or subject-level covariates "
            f"with paired_col): columns={design_names}"
        )
    if X.shape[0] <= X.shape[1]:
        fail(
            f"insufficient samples ({X.shape[0]}) for {X.shape[1]} design parameters "
            "(need n_samples > n_parameters for residual df)"
        )

    Y = mat[samples].to_numpy(dtype=float)
    x_case = mat[case_cols].to_numpy(dtype=float)
    x_ctrl = mat[ctrl_cols].to_numpy(dtype=float)
    mean1 = np.nanmean(x_case, axis=1)
    mean2 = np.nanmean(x_ctrl, axis=1)
    ave_expr = 0.5 * (mean1 + mean2)

    n_feat, n_samp = Y.shape
    p = X.shape[1]
    log2fc = np.full(n_feat, np.nan, dtype=float)
    s2 = np.full(n_feat, np.nan, dtype=float)
    df = np.full(n_feat, np.nan, dtype=float)
    v_case = np.full(n_feat, np.nan, dtype=float)

    complete_rows = np.all(np.isfinite(Y), axis=1)
    if np.any(complete_rows):
        Yc = Y[complete_rows].T  # n_samp x n_comp
        XtX_inv = np.linalg.inv(X.T @ X)
        beta = XtX_inv @ (X.T @ Yc)  # p x n_comp
        resid = Yc - X @ beta
        df_c = float(n_samp - p)
        rss = np.sum(resid ** 2, axis=0)
        log2fc[complete_rows] = beta[1, :]
        s2[complete_rows] = rss / df_c
        df[complete_rows] = df_c
        v_case[complete_rows] = float(XtX_inv[1, 1])

    partial_idx = np.where(~complete_rows)[0]
    for i in partial_idx:
        obs = np.isfinite(Y[i])
        if int(obs.sum()) <= p:
            continue
        Xi = X[obs]
        if len(np.unique(Xi[:, 1])) < 2 or np.linalg.matrix_rank(Xi) < p:
            continue
        yi = Y[i, obs]
        XtXi_inv = np.linalg.inv(Xi.T @ Xi)
        beta_i = XtXi_inv @ (Xi.T @ yi)
        resid_i = yi - Xi @ beta_i
        df_i = float(obs.sum() - p)
        log2fc[i] = float(beta_i[1])
        s2[i] = float(np.sum(resid_i ** 2) / df_i)
        df[i] = df_i
        v_case[i] = float(XtXi_inv[1, 1])

    valid = np.isfinite(log2fc) & np.isfinite(s2) & np.isfinite(v_case) & (df > 0)
    d0, s0_sq, shrunk = _ebayes_shrink_variance(s2, df)
    df_total = df + d0
    s2_post = np.full(n_feat, np.nan, dtype=float)
    if shrunk:
        s2_post[valid] = (d0 * s0_sq + df[valid] * np.nan_to_num(s2[valid], nan=s0_sq)) / df_total[valid]
    else:
        s2_post[valid] = s2[valid]

    se = np.sqrt(np.maximum(s2_post * v_case, 0.0))
    t_stat = np.full(n_feat, np.nan, dtype=float)
    ok = valid & np.isfinite(se) & (se > 1e-12)
    t_stat[ok] = log2fc[ok] / se[ok]
    pvals = np.full(n_feat, np.nan, dtype=float)
    pvals[ok] = 2.0 * stats.t.sf(np.abs(t_stat[ok]), df=df_total[ok])
    padj = bh_fdr(pvals)

    return {
        "log2fc": log2fc,
        "mean_case": mean1,
        "mean_control": mean2,
        "ave_expr": ave_expr,
        "stat": t_stat,
        "pvalue": pvals,
        "padj": padj,
        "d0": round(float(d0), 4),
        "s0": round(float(math.sqrt(max(s0_sq, 0.0))), 4),
        "shrunk": shrunk,
        "n_case": len(case_cols),
        "n_control": len(ctrl_cols),
        "n_pairs": n_pairs,
        "design_columns": design_names,
    }


def read_gmt(path: str) -> dict[str, list[str]]:
    if not os.path.exists(path):
        fail(f"GMT file not found: {path}")
    sets: dict[str, list[str]] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = [p.strip() for p in line.rstrip("\n").split("\t") if p.strip()]
            if len(parts) < 3:
                continue
            name = parts[0]
            genes = list(dict.fromkeys(parts[2:]))
            sets[name] = genes
    return sets


def normalize_gene_id(val: str) -> str:
    """Extract primary gene symbol / accession from semicolon-delimited protein group IDs."""
    text = str(val).strip()
    if ";" in text:
        text = text.split(";")[0].strip()
    return text


def clean_sample_name(col: str) -> str:
    """Strip common MaxQuant/FragPipe intensity prefixes/suffixes for metadata matching."""
    c = str(col).strip()
    c = re.sub(r"^LFQ intensity\s+", "", c, flags=re.IGNORECASE)
    c = re.sub(r"\s+MaxLFQ Intensity$", "", c, flags=re.IGNORECASE)
    c = re.sub(r"\s+Intensity$", "", c, flags=re.IGNORECASE)
    return c.strip()


def write_artifact(
    path: str | os.PathLike[str],
    tool: str,
    title: str,
    *,
    skill: str = "proteomics-workflow",
    inputs: tuple[str | None, ...] | list[str | None] = (),
    parameters: dict[str, Any] | None = None,
    shape: tuple[int, int] | None = None,
    kind_override: str | None = None,
) -> str:
    """Write a contract-1.0.0 .phi-artifact.json sidecar beside path and return path."""
    p = Path(path)
    ext = p.suffix.lower()
    figures = {".png": "image/png", ".pdf": "application/pdf", ".svg": "image/svg+xml"}
    tables = {".tsv": "text/tab-separated-values", ".csv": "text/csv"}
    if ext in figures:
        kind, media = kind_override or "figure", figures[ext]
    elif ext in tables:
        kind, media = kind_override or "table", tables[ext]
    else:
        raise ValueError(f"unsupported artifact extension: {ext}")

    descriptor: dict[str, Any] = {
        "contractVersion": "1.0.0",
        "kind": kind,
        "file": p.name,
        "mediaType": media,
        "title": title[:200],
        "provenance": {
            "createdAt": datetime.now(timezone.utc).isoformat(),
            "tool": tool,
            "skill": skill,
        },
    }
    if kind == "figure":
        block: dict[str, Any] = {"format": ext[1:]}
        if ext == ".png":
            with open(p, "rb") as fh:
                header = fh.read(24)
            if header[:8] == b"\x89PNG\r\n\x1a\n":
                w, h = struct.unpack(">II", header[16:24])
                block["widthPx"], block["heightPx"] = int(w), int(h)
        descriptor["figure"] = block
    elif kind == "table" and shape is not None:
        descriptor["table"] = {"rows": int(shape[0]), "columns": int(shape[1])}

    cwd = Path.cwd().resolve()
    prov_inputs = []
    for ip_raw in inputs:
        if not ip_raw:
            continue
        ip = Path(ip_raw)
        try:
            rel = ip.resolve().relative_to(cwd)
        except ValueError:
            continue
        entry: dict[str, Any] = {"path": str(rel)}
        if ip.is_file():
            entry["sha256"] = hashlib.sha256(ip.read_bytes()).hexdigest()
        prov_inputs.append(entry)
    if prov_inputs:
        descriptor["provenance"]["inputs"] = prov_inputs
    if parameters:
        descriptor["provenance"]["parameters"] = parameters

    target = p.with_name(p.name + ".phi-artifact.json")
    tmp = target.with_name(target.name + ".tmp")
    tmp.write_text(json.dumps(descriptor, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, target)
    return str(p)
