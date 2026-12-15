#!/usr/bin/env python3
"""Patient-grouped, leak-free weakly supervised cohort modeling (L2 linear & tanh-attention MIL)."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    detect_phi_columns,
    emit,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-cohort-mil"
EXCLUDED_META_COLS = frozenset(
    {
        "slide_id",
        "tile_id",
        "tile_path",
        "patient_id",
        "case_id",
        "n_tiles_used",
        "x_px",
        "y_px",
        "x_um",
        "y_um",
        "src_x_orig",
        "src_y_orig",
        "level",
        "downsample",
        "tile_size_px",
        "mpp",
        "mpp_x",
        "mpp_y",
        "qc_pass",
        "qc_reasons",
    }
)


def _safe_col_median(mat: np.ndarray) -> np.ndarray:
    """Compute column-wise finite median without RuntimeWarning on all-NaN columns."""
    d = mat.shape[1]
    med = np.zeros(d, dtype=np.float64)
    for j in range(d):
        col = mat[:, j]
        ok = col[np.isfinite(col)]
        if ok.size > 0:
            med[j] = float(np.median(ok))
    return med


def _compute_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=np.int64)
    y_score = np.asarray(y_score, dtype=np.float64)
    n_pos = int(np.sum(y_true == 1))
    n_neg = int(np.sum(y_true == 0))
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = stats.rankdata(y_score, method="average")
    pos_rank_sum = float(np.sum(ranks[y_true == 1]))
    return float((pos_rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def _roc_curve_points(y_true: np.ndarray, y_score: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    order = np.argsort(-y_score, kind="mergesort")
    y_sorted = y_true[order]
    s_sorted = y_score[order]
    distinct = np.where(np.diff(s_sorted) != 0)[0]
    threshold_idxs = np.r_[distinct, y_sorted.size - 1]
    tps = np.cumsum(y_sorted == 1)[threshold_idxs]
    fps = (1 + threshold_idxs) - tps
    n_pos = max(1, int(np.sum(y_true == 1)))
    n_neg = max(1, int(np.sum(y_true == 0)))
    tpr = np.r_[0.0, tps / n_pos]
    fpr = np.r_[0.0, fps / n_neg]
    thresholds = np.r_[np.inf, s_sorted[threshold_idxs]]
    return fpr, tpr, thresholds


def _pr_curve_and_auprc(y_true: np.ndarray, y_score: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    order = np.argsort(-y_score, kind="mergesort")
    y_sorted = y_true[order]
    s_sorted = y_score[order]
    distinct = np.where(np.diff(s_sorted) != 0)[0]
    threshold_idxs = np.r_[distinct, y_sorted.size - 1]
    tps = np.cumsum(y_sorted == 1)[threshold_idxs]
    n_pos = int(np.sum(y_true == 1))
    if n_pos == 0:
        return np.array([0.0, 1.0]), np.array([1.0, 0.0]), float("nan")
    recall = np.r_[0.0, tps / n_pos]
    precision = np.r_[1.0, tps / (1 + threshold_idxs)]
    auprc = float(np.sum(np.diff(recall) * precision[1:]))
    return recall, precision, auprc


def _make_patient_folds(
    patients: np.ndarray,
    y: np.ndarray,
    task: str,
    n_splits: int,
    seed: int,
) -> np.ndarray:
    """Assign fold IDs (0..n_splits-1) strictly by patient_id (zero patient leakage)."""
    rng = np.random.default_rng(seed)
    unique_patients = np.unique(patients)
    if len(unique_patients) < n_splits:
        raise ValueError(
            f"Cannot create --n-splits={n_splits} patient-grouped folds with only {len(unique_patients)} unique patients"
        )

    perm = rng.permutation(len(unique_patients))
    unique_patients = unique_patients[perm]

    fold_of_patient: dict[str, int] = {}
    fold_sizes = np.zeros(n_splits, dtype=np.int64)

    if task == "binary":
        fold_pos = np.zeros(n_splits, dtype=np.int64)
        pat_stats = []
        for p in unique_patients:
            mask = patients == p
            p_n = int(mask.sum())
            p_pos = int(np.sum(y[mask] == 1))
            pat_stats.append((p_pos > 0, p_n, p_pos, str(p)))
        pat_stats.sort(key=lambda t: (t[0], t[1]), reverse=True)
        n_pos_patients = sum(1 for t in pat_stats if t[0])
        n_neg_patients = len(pat_stats) - n_pos_patients
        if n_pos_patients < n_splits or n_neg_patients < n_splits:
            raise ValueError(
                f"Stratified patient CV with --n-splits={n_splits} requires at least {n_splits} positive "
                f"and {n_splits} negative patients (found {n_pos_patients} positive, {n_neg_patients} negative)"
            )
        for is_pos, p_n, p_pos, p_id in pat_stats:
            if is_pos:
                target_fold = int(np.lexsort((fold_sizes, fold_pos))[0])
            else:
                fold_neg = fold_sizes - fold_pos
                target_fold = int(np.lexsort((fold_sizes, fold_neg))[0])
            fold_of_patient[p_id] = target_fold
            fold_sizes[target_fold] += p_n
            fold_pos[target_fold] += p_pos
    else:
        # Snake-draft patients sorted by mean target value to balance both target range and fold size
        pat_stats_reg = []
        for p in unique_patients:
            mask = patients == p
            pat_stats_reg.append((float(np.mean(y[mask])), int(mask.sum()), str(p)))
        pat_stats_reg.sort(key=lambda t: t[0])
        for rank_idx, (_, p_n, p_id) in enumerate(pat_stats_reg):
            block = rank_idx // n_splits
            pos_in_block = rank_idx % n_splits
            target_fold = pos_in_block if (block % 2 == 0) else (n_splits - 1 - pos_in_block)
            fold_of_patient[p_id] = target_fold
            fold_sizes[target_fold] += p_n

    return np.array([fold_of_patient[str(p)] for p in patients], dtype=np.int64)


def _standardize_train_val(x_tr: np.ndarray, x_va: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fit median imputation + z-score standardization strictly on train fold."""
    med = _safe_col_median(x_tr)
    tr = np.where(np.isfinite(x_tr), x_tr, med)
    va = np.where(np.isfinite(x_va), x_va, med)
    mean = np.mean(tr, axis=0)
    std = np.std(tr, axis=0)
    safe_std = np.where(std > 1e-8, std, 1.0)
    return (tr - mean) / safe_std, (va - mean) / safe_std


def _fit_l2_logistic(x_tr: np.ndarray, y_tr: np.ndarray, l2_reg: float) -> tuple[np.ndarray, float]:
    n, d = x_tr.shape
    n_pos = max(1, int(np.sum(y_tr == 1)))
    n_neg = max(1, int(np.sum(y_tr == 0)))
    sample_w = np.where(y_tr == 1, n / (2.0 * n_pos), n / (2.0 * n_neg))

    def loss_and_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        w = params[:d]
        b = params[d]
        z = x_tr @ w + b
        # Overflow-safe exact softplus BCE with exact analytic gradient everywhere on R
        loss_vec = np.logaddexp(0.0, z) - y_tr * z
        loss = float(np.mean(sample_w * loss_vec) + 0.5 * l2_reg * np.dot(w, w) / n)
        p = special.expit(z)
        diff = (sample_w * (p - y_tr)) / n
        grad_w = x_tr.T @ diff + (l2_reg / n) * w
        grad_b = float(np.sum(diff))
        return loss, np.concatenate([grad_w, [grad_b]])

    res = optimize.minimize(
        loss_and_grad,
        x0=np.zeros(d + 1, dtype=np.float64),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 500},
    )
    return res.x[:d], float(res.x[d])


def _fit_ridge(x_tr: np.ndarray, y_tr: np.ndarray, l2_reg: float) -> tuple[np.ndarray, float]:
    _, d = x_tr.shape
    y_mean = float(np.mean(y_tr))
    yc = y_tr - y_mean
    a = x_tr.T @ x_tr + l2_reg * np.eye(d, dtype=np.float64)
    w = np.linalg.solve(a, x_tr.T @ yc)
    return w, y_mean


def _fit_predict_attention_mil(
    bags_tr: list[np.ndarray],
    y_tr: np.ndarray,
    bags_va: list[np.ndarray],
    task: str,
    l2_reg: float,
    attn_dim: int,
    seed: int,
) -> tuple[np.ndarray, list[np.ndarray], np.ndarray]:
    """Ilse et al. (2018) tanh-attention MIL with exact analytic gradients via L-BFGS-B."""
    all_tr = np.vstack(bags_tr)
    med = _safe_col_median(all_tr)
    all_tr_imp = np.where(np.isfinite(all_tr), all_tr, med)
    mean = np.mean(all_tr_imp, axis=0)
    std = np.std(all_tr_imp, axis=0)
    safe_std = np.where(std > 1e-8, std, 1.0)

    def _norm_bag(b: np.ndarray) -> np.ndarray:
        return (np.where(np.isfinite(b), b, med) - mean) / safe_std

    tr_norm = [_norm_bag(b) for b in bags_tr]
    va_norm = [_norm_bag(b) for b in bags_va]
    n_bags = len(tr_norm)
    d = tr_norm[0].shape[1]
    m = max(2, attn_dim)

    rng = np.random.default_rng(seed)
    scale = 0.1 / math.sqrt(max(1, d))
    v0 = rng.normal(0.0, scale, size=(d, m))
    bv0 = np.zeros(m, dtype=np.float64)
    wa0 = rng.normal(0.0, 0.1 / math.sqrt(m), size=m)
    beta0 = np.zeros(d, dtype=np.float64)
    b0 = float(np.mean(y_tr)) if task == "regression" else 0.0
    theta0 = np.concatenate([v0.ravel(), bv0, wa0, beta0, [b0]])

    if task == "binary":
        n_pos = max(1, int(np.sum(y_tr == 1)))
        n_neg = max(1, int(np.sum(y_tr == 0)))
        bag_w = np.where(y_tr == 1, n_bags / (2.0 * n_pos), n_bags / (2.0 * n_neg))
    else:
        bag_w = np.ones(n_bags, dtype=np.float64)

    s_v = d * m
    s_bv = s_v + m
    s_wa = s_bv + m
    s_beta = s_wa + d

    def _unpack(theta: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
        return (
            theta[:s_v].reshape(d, m),
            theta[s_v:s_bv],
            theta[s_bv:s_wa],
            theta[s_wa:s_beta],
            float(theta[s_beta]),
        )

    def loss_and_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        v_mat, bv, wa, beta, bias = _unpack(theta)
        total_loss = 0.0
        g_v = np.zeros_like(v_mat)
        g_bv = np.zeros_like(bv)
        g_wa = np.zeros_like(wa)
        g_beta = np.zeros_like(beta)
        g_bias = 0.0

        for i, h in enumerate(tr_norm):
            u = np.tanh(h @ v_mat + bv)  # (K, M)
            logits_a = u @ wa  # (K,)
            logits_a = logits_a - np.max(logits_a)
            exp_a = np.exp(logits_a)
            attn = exp_a / float(np.sum(exp_a))  # (K,)
            z_bag = attn @ h  # (D,)
            pred_lin = float(np.dot(z_bag, beta) + bias)

            if task == "binary":
                total_loss += float(bag_w[i] * (np.logaddexp(0.0, pred_lin) - y_tr[i] * pred_lin)) / n_bags
                d_lin = float(bag_w[i] * (special.expit(pred_lin) - y_tr[i])) / n_bags
            else:
                err = pred_lin - float(y_tr[i])
                total_loss += 0.5 * float(bag_w[i] * err * err) / n_bags
                d_lin = float(bag_w[i] * err) / n_bags

            g_beta += d_lin * z_bag
            g_bias += d_lin
            d_z = d_lin * beta  # (D,)
            d_attn = h @ d_z  # (K,)
            d_logits_a = attn * (d_attn - float(np.dot(attn, d_attn)))  # (K,)
            g_wa += u.T @ d_logits_a
            d_u = np.outer(d_logits_a, wa) * (1.0 - u * u)  # (K, M)
            g_v += h.T @ d_u
            g_bv += np.sum(d_u, axis=0)

        reg = l2_reg / n_bags
        total_loss += 0.5 * reg * float(np.sum(v_mat * v_mat) + np.sum(wa * wa) + np.sum(beta * beta))
        g_v += reg * v_mat
        g_wa += reg * wa
        g_beta += reg * beta
        grad = np.concatenate([g_v.ravel(), g_bv, g_wa, g_beta, [g_bias]])
        return total_loss, grad

    res = optimize.minimize(
        loss_and_grad,
        x0=theta0,
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 250},
    )
    v_mat, bv, wa, beta, bias = _unpack(res.x)

    preds = np.empty(len(va_norm), dtype=np.float64)
    va_attns: list[np.ndarray] = []
    for i, h in enumerate(va_norm):
        u = np.tanh(h @ v_mat + bv)
        logits_a = u @ wa
        logits_a = logits_a - np.max(logits_a)
        exp_a = np.exp(logits_a)
        attn = exp_a / float(np.sum(exp_a))
        va_attns.append(attn)
        pred_lin = float(np.dot(attn @ h, beta) + bias)
        preds[i] = float(special.expit(pred_lin)) if task == "binary" else pred_lin
    return preds, va_attns, beta


def _parse_target(series: pd.Series, task_arg: str) -> tuple[np.ndarray, str, dict[str, Any]]:
    if series.isna().any():
        raise ValueError("Target column contains missing (NaN) values after aligning with slides")

    unique_vals = series.unique()
    if task_arg == "binary" or (task_arg == "auto" and len(unique_vals) == 2):
        if len(unique_vals) != 2:
            raise ValueError(f"Binary task requires exactly 2 unique target values (found {len(unique_vals)})")
        num_try = pd.to_numeric(series, errors="coerce")
        if num_try.notna().all() and set(num_try.unique().tolist()) == {0, 1}:
            y = num_try.to_numpy(dtype=np.int64)
            return y, "binary", {"negative_class": "0", "positive_class": "1"}
        sorted_labels = sorted(str(v) for v in unique_vals)
        mapping = {sorted_labels[0]: 0, sorted_labels[1]: 1}
        y = np.array([mapping[str(v)] for v in series], dtype=np.int64)
        return y, "binary", {"negative_class": sorted_labels[0], "positive_class": sorted_labels[1]}

    num = pd.to_numeric(series, errors="coerce")
    if num.isna().any():
        raise ValueError(
            f"Target column has {len(unique_vals)} non-numeric classes; only binary classification or numeric regression is supported"
        )
    y = num.to_numpy(dtype=np.float64)
    if np.unique(y).size < 2:
        raise ValueError("Continuous target column is constant across slides")
    return y, "regression", {}


@click.command()
@click.option("--labels", "labels_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--target-col", "target_col", required=True, type=str)
@click.option("--output-dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--slide-features", "slide_features_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--tile-features", "tile_features_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--mode", default="pooled_linear", type=click.Choice(["pooled_linear", "attention_mil"]), show_default=True)
@click.option("--task", "task_arg", default="auto", type=click.Choice(["auto", "binary", "regression"]), show_default=True)
@click.option("--patient-col", "patient_col", default="patient_id", type=str, show_default=True)
@click.option("--allow-slide-as-patient", "allow_slide_as_patient", is_flag=True, default=False)
@click.option("--n-splits", "n_splits", default=5, type=int, show_default=True)
@click.option("--l2-reg", "l2_reg", default=1.0, type=float, show_default=True)
@click.option("--attention-dim", "attention_dim", default=8, type=int, show_default=True)
@click.option("--n-permutations", "n_permutations", default=0, type=int, show_default=True)
@click.option("--seed", default=42, type=int, show_default=True)
@handle_errors
def main(
    labels_path: str,
    target_col: str,
    output_dir: str,
    slide_features_path: str | None,
    tile_features_path: str | None,
    mode: str,
    task_arg: str,
    patient_col: str,
    allow_slide_as_patient: bool,
    n_splits: int,
    l2_reg: float,
    attention_dim: int,
    n_permutations: int,
    seed: int,
) -> None:
    if n_splits < 2:
        raise ValueError(f"--n-splits must be >= 2 (got {n_splits})")
    if not math.isfinite(l2_reg) or l2_reg <= 0:
        raise ValueError(f"--l2-reg must be a finite number > 0 (got {l2_reg})")
    if attention_dim < 2:
        raise ValueError(f"--attention-dim must be >= 2 (got {attention_dim})")
    if n_permutations < 0:
        raise ValueError(f"--n-permutations must be >= 0 (got {n_permutations})")

    if slide_features_path and tile_features_path:
        raise ValueError("Provide either --slide-features (pooled_linear) OR --tile-features (attention_mil), not both")
    if mode == "pooled_linear" and not slide_features_path:
        raise ValueError("--slide-features is required when --mode pooled_linear")
    if mode == "attention_mil" and not tile_features_path:
        raise ValueError("--tile-features is required when --mode attention_mil")

    ldf = read_table(labels_path)
    if ldf.empty:
        raise ValueError(f"Labels table is empty: {labels_path}")
    phi_cols = detect_phi_columns(ldf.columns)
    warnings: list[str] = []
    if phi_cols:
        ldf = ldf.drop(columns=phi_cols)
        warnings.append(f"Dropped PHI columns from labels table: {', '.join(phi_cols)}")

    if "slide_id" not in ldf.columns:
        raise ValueError(f"Labels table must contain 'slide_id': {labels_path}")
    if target_col not in ldf.columns:
        raise ValueError(f"Target column '{target_col}' not found in {labels_path}")

    if ldf["slide_id"].isna().any():
        raise ValueError("Labels table contains missing (NaN) slide_id values")
    ldf["slide_id"] = ldf["slide_id"].astype(str).str.strip()
    if (ldf["slide_id"] == "").any():
        raise ValueError("Labels table contains empty slide_id values")
    if ldf["slide_id"].duplicated().any():
        raise ValueError("Duplicate slide_id entries found in --labels table")

    if patient_col in ldf.columns:
        if ldf[patient_col].isna().any() or (ldf[patient_col].astype(str).str.strip() == "").any():
            raise ValueError(f"Patient grouping column '{patient_col}' contains missing or empty values")
        ldf["_patient_group"] = ldf[patient_col].astype(str).str.strip()
    elif allow_slide_as_patient:
        ldf["_patient_group"] = ldf["slide_id"]
        warnings.append(
            f"Patient column '{patient_col}' not found; using slide_id as patient group (--allow-slide-as-patient)."
        )
    else:
        raise ValueError(
            f"Patient grouping column '{patient_col}' not found in {labels_path}. "
            "Supply patient_id to prevent cross-fold patient leakage, or pass --allow-slide-as-patient if slides are strictly 1:1 with patients."
        )

    pat_label_nunique = ldf.groupby("_patient_group")[target_col].nunique(dropna=False)
    conflicting = pat_label_nunique[pat_label_nunique > 1].index.tolist()
    if conflicting:
        warnings.append(
            f"{len(conflicting)} patient(s) have conflicting '{target_col}' values across multiple slides: "
            + ", ".join(conflicting[:5])
        )

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    primary_input = slide_features_path if mode == "pooled_linear" else str(tile_features_path)

    if mode == "pooled_linear":
        assert slide_features_path is not None
        fdf = read_table(slide_features_path)
        if "slide_id" not in fdf.columns:
            raise ValueError(f"--slide-features must contain 'slide_id': {slide_features_path}")
        if fdf["slide_id"].isna().any():
            raise ValueError("--slide-features contains missing (NaN) slide_id values")
        fdf["slide_id"] = fdf["slide_id"].astype(str).str.strip()
        if (fdf["slide_id"] == "").any():
            raise ValueError("--slide-features contains empty slide_id values")
        if fdf["slide_id"].duplicated().any():
            raise ValueError("Duplicate slide_id entries found in --slide-features")

        phi_f = detect_phi_columns(fdf.columns)
        if phi_f:
            fdf = fdf.drop(columns=phi_f)
            warnings.append(f"Dropped PHI columns from slide features table: {', '.join(phi_f)}")
        fdf_clean = fdf.drop(columns=[c for c in (target_col, "_patient_group") if c in fdf.columns])

        merged = ldf[["slide_id", "_patient_group", target_col]].merge(fdf_clean, on="slide_id", how="inner")
        if len(merged) < n_splits:
            raise ValueError(f"Only {len(merged)} matched slides between labels and features (n_splits={n_splits})")
        min_side = min(len(ldf), len(fdf_clean))
        if min_side > 0 and (len(merged) / min_side) < 0.5:
            warnings.append(f"Low slide_id overlap between labels ({len(ldf)}) and features ({len(fdf_clean)}): {len(merged)} matched.")

        feat_cols = [
            c
            for c in fdf_clean.columns
            if c not in EXCLUDED_META_COLS and c != target_col and pd.api.types.is_numeric_dtype(merged[c])
        ]
        if not feat_cols:
            raise ValueError("No numeric feature columns found in --slide-features")

        y, task, class_map = _parse_target(merged[target_col], task_arg)
        patients = merged["_patient_group"].to_numpy(dtype=str)
        slide_ids = merged["slide_id"].to_numpy(dtype=str)
        x_mat = merged[feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)

        folds = _make_patient_folds(patients, y, task=task, n_splits=n_splits, seed=seed)
        oof_pred = np.full(len(y), np.nan, dtype=np.float64)
        fold_weights = np.zeros((n_splits, len(feat_cols)), dtype=np.float64)

        for k in range(n_splits):
            va_mask = folds == k
            tr_mask = ~va_mask
            x_tr, x_va = _standardize_train_val(x_mat[tr_mask], x_mat[va_mask])
            if task == "binary":
                w, b = _fit_l2_logistic(x_tr, y[tr_mask], l2_reg=l2_reg)
                oof_pred[va_mask] = special.expit(x_va @ w + b)
            else:
                w, b = _fit_ridge(x_tr, y[tr_mask], l2_reg=l2_reg)
                oof_pred[va_mask] = x_va @ w + b
            fold_weights[k] = w

        attention_tsv: str | None = None
    else:
        assert tile_features_path is not None
        tdf = read_table(tile_features_path)
        if "slide_id" not in tdf.columns:
            raise ValueError(f"--tile-features must contain 'slide_id': {tile_features_path}")
        if tdf["slide_id"].isna().any():
            raise ValueError("--tile-features contains missing (NaN) slide_id values")
        tdf["slide_id"] = tdf["slide_id"].astype(str).str.strip()
        phi_t = detect_phi_columns(tdf.columns)
        if phi_t:
            tdf = tdf.drop(columns=phi_t)
            warnings.append(f"Dropped PHI columns from tile features table: {', '.join(phi_t)}")
        if "tile_id" not in tdf.columns:
            tdf["tile_id"] = [f"tile_{i}" for i in range(len(tdf))]

        feat_cols = [
            c
            for c in tdf.columns
            if c not in EXCLUDED_META_COLS and c != target_col and pd.api.types.is_numeric_dtype(tdf[c])
        ]
        if not feat_cols:
            raise ValueError("No numeric feature columns found in --tile-features")

        tile_groups = {str(sid): grp for sid, grp in tdf.groupby("slide_id", sort=False) if len(grp) > 0}
        sub_l = ldf[ldf["slide_id"].isin(tile_groups)].reset_index(drop=True)
        if len(sub_l) < n_splits:
            raise ValueError(f"Only {len(sub_l)} matched slides between labels and tile table (n_splits={n_splits})")
        min_side = min(len(ldf), len(tile_groups))
        if min_side > 0 and (len(sub_l) / min_side) < 0.5:
            warnings.append(
                f"Low slide_id overlap between labels ({len(ldf)}) and tile bags ({len(tile_groups)}): {len(sub_l)} matched."
            )

        y, task, class_map = _parse_target(sub_l[target_col], task_arg)
        patients = sub_l["_patient_group"].to_numpy(dtype=str)
        slide_ids = sub_l["slide_id"].to_numpy(dtype=str)
        bags = [tile_groups[sid][feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64) for sid in slide_ids]
        bag_tile_ids = [tile_groups[sid]["tile_id"].astype(str).tolist() for sid in slide_ids]

        folds = _make_patient_folds(patients, y, task=task, n_splits=n_splits, seed=seed)
        oof_pred = np.full(len(y), np.nan, dtype=np.float64)
        fold_weights = np.zeros((n_splits, len(feat_cols)), dtype=np.float64)
        attn_rows: list[dict[str, Any]] = []

        for k in range(n_splits):
            va_idx = np.where(folds == k)[0]
            tr_idx = np.where(folds != k)[0]
            preds_k, va_attns, beta_k = _fit_predict_attention_mil(
                bags_tr=[bags[i] for i in tr_idx],
                y_tr=y[tr_idx],
                bags_va=[bags[i] for i in va_idx],
                task=task,
                l2_reg=l2_reg,
                attn_dim=attention_dim,
                seed=seed + k,
            )
            oof_pred[va_idx] = preds_k
            fold_weights[k] = beta_k
            for local_i, global_i in enumerate(va_idx):
                weights_bag = va_attns[local_i]
                tids = bag_tile_ids[global_i]
                for t_id, a_w in zip(tids, weights_bag):
                    attn_rows.append(
                        {
                            "slide_id": slide_ids[global_i],
                            "patient_id": patients[global_i],
                            "fold": int(k),
                            "tile_id": t_id,
                            "attention_weight": round(float(a_w), 6),
                        }
                    )

        attn_df = pd.DataFrame(attn_rows).sort_values(["slide_id", "attention_weight"], ascending=[True, False]).reset_index(drop=True)
        attention_tsv = write_table(attn_df, out_dir / "mil_tile_attention.tsv")

    for k in range(n_splits):
        va_pats = set(patients[folds == k].tolist())
        tr_pats = set(patients[folds != k].tolist())
        if va_pats & tr_pats:
            raise RuntimeError("Internal leakage guard triggered: patient overlap detected across CV folds")

    pred_df = pd.DataFrame(
        {
            "slide_id": slide_ids,
            "patient_id": patients,
            "fold": folds,
            "y_true": y,
            "y_pred": np.round(oof_pred, 6),
        }
    )
    pred_tsv = write_table(pred_df, out_dir / "mil_cv_predictions.tsv")

    mean_w = np.mean(fold_weights, axis=0)
    std_w = np.std(fold_weights, axis=0, ddof=1) if n_splits > 1 else np.zeros_like(mean_w)
    imp_df = (
        pd.DataFrame(
            {
                "feature": feat_cols,
                "mean_weight": np.round(mean_w, 6),
                "std_weight": np.round(std_w, 6),
                "abs_weight": np.round(np.abs(mean_w), 6),
            }
        )
        .sort_values("abs_weight", ascending=False)
        .reset_index(drop=True)
    )
    imp_tsv = write_table(imp_df, out_dir / "mil_feature_importance.tsv")

    metrics: dict[str, Any] = {}
    figures: list[str] = []

    if task == "binary":
        auroc = _compute_auroc(y, oof_pred)
        fpr, tpr, thresholds = _roc_curve_points(y, oof_pred)
        recall, precision, auprc = _pr_curve_and_auprc(y, oof_pred)
        j_idx = int(np.argmax(tpr - fpr))
        best_thr = float(thresholds[j_idx]) if math.isfinite(float(thresholds[j_idx])) else 0.5
        y_hat = (oof_pred >= best_thr).astype(np.int64)
        tp = int(np.sum((y == 1) & (y_hat == 1)))
        tn = int(np.sum((y == 0) & (y_hat == 0)))
        fp = int(np.sum((y == 0) & (y_hat == 1)))
        fn = int(np.sum((y == 1) & (y_hat == 0)))
        sens = tp / max(1, tp + fn)
        spec = tn / max(1, tn + fp)
        bal_acc = 0.5 * (sens + spec)
        fold_aucs = [_compute_auroc(y[folds == k], oof_pred[folds == k]) for k in range(n_splits)]
        valid_faucs = [a for a in fold_aucs if math.isfinite(a)]

        metrics = {
            "oof_auroc": round(auroc, 4) if math.isfinite(auroc) else None,
            "oof_auprc": round(auprc, 4) if math.isfinite(auprc) else None,
            "fold_auroc_mean": round(float(np.mean(valid_faucs)), 4) if valid_faucs else None,
            "fold_auroc_std": round(float(np.std(valid_faucs, ddof=1)) if len(valid_faucs) > 1 else 0.0, 4) if valid_faucs else None,
            "balanced_accuracy": round(bal_acc, 4),
            "sensitivity": round(sens, 4),
            "specificity": round(spec, 4),
            "youden_threshold": round(best_thr, 4),
            **class_map,
        }

        if n_permutations > 0 and math.isfinite(auroc):
            rng_p = np.random.default_rng(seed + 999)
            uniq_p = np.unique(patients)
            pat_to_y = {str(p): int(round(float(np.mean(y[patients == p])))) for p in uniq_p}
            pat_labels = np.array([pat_to_y[str(p)] for p in uniq_p], dtype=np.int64)
            ge_count = 0
            for _ in range(n_permutations):
                perm_labels = rng_p.permutation(pat_labels)
                pmap = dict(zip(uniq_p.tolist(), perm_labels.tolist()))
                y_perm = np.array([pmap[str(p)] for p in patients], dtype=np.int64)
                if _compute_auroc(y_perm, oof_pred) >= auroc:
                    ge_count += 1
            metrics["permutation_p_value"] = round((ge_count + 1) / (n_permutations + 1), 5)

        try:
            configure_matplotlib()
            import matplotlib.pyplot as plt

            fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
            axes[0].plot(fpr, tpr, color="#4F46E5", lw=2.0, label=f"OOF AUROC = {auroc:.3f}")
            axes[0].plot([0, 1], [0, 1], ls="--", color="#9CA3AF", lw=1.0)
            axes[0].set_xlabel("False Positive Rate")
            axes[0].set_ylabel("True Positive Rate")
            axes[0].set_title(f"Patient-Grouped CV ROC ({mode})")
            axes[0].legend(loc="lower right", frameon=False)

            prev = float(np.mean(y == 1))
            axes[1].plot(recall, precision, color="#0D9488", lw=2.0, label=f"OOF AUPRC = {auprc:.3f}")
            axes[1].axhline(prev, ls="--", color="#9CA3AF", lw=1.0, label=f"Baseline = {prev:.2f}")
            axes[1].set_xlabel("Recall")
            axes[1].set_ylabel("Precision")
            axes[1].set_title(f"Patient-Grouped CV PR ({mode})")
            axes[1].legend(loc="lower left", frameon=False)

            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "mil_cv_performance.png"))
        except Exception:  # noqa: BLE001
            pass
    else:
        rmse = float(np.sqrt(np.mean((y - oof_pred) ** 2)))
        mae = float(np.mean(np.abs(y - oof_pred)))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = float(1.0 - np.sum((y - oof_pred) ** 2) / ss_tot) if ss_tot > 1e-12 else float("nan")
        sp_r, sp_p = stats.spearmanr(y, oof_pred) if np.unique(oof_pred).size >= 2 else (float("nan"), float("nan"))
        pe_r, pe_p = stats.pearsonr(y, oof_pred) if np.unique(oof_pred).size >= 2 else (float("nan"), float("nan"))
        metrics = {
            "oof_r2": round(r2, 4) if math.isfinite(r2) else None,
            "oof_rmse": round(rmse, 4),
            "oof_mae": round(mae, 4),
            "oof_spearman_r": round(float(sp_r), 4) if math.isfinite(float(sp_r)) else None,
            "oof_spearman_p": float(sp_p) if math.isfinite(float(sp_p)) else None,
            "oof_pearson_r": round(float(pe_r), 4) if math.isfinite(float(pe_r)) else None,
            "oof_pearson_p": float(pe_p) if math.isfinite(float(pe_p)) else None,
        }
        if n_permutations > 0 and math.isfinite(float(sp_r)):
            rng_p = np.random.default_rng(seed + 999)
            uniq_p = np.unique(patients)
            pat_to_y = {str(p): float(np.mean(y[patients == p])) for p in uniq_p}
            pat_vals = np.array([pat_to_y[str(p)] for p in uniq_p], dtype=np.float64)
            ge_count = 0
            obs_abs_r = abs(float(sp_r))
            for _ in range(n_permutations):
                perm_vals = rng_p.permutation(pat_vals)
                pmap = dict(zip(uniq_p.tolist(), perm_vals.tolist()))
                y_perm = np.array([pmap[str(p)] for p in patients], dtype=np.float64)
                r_perm, _ = stats.spearmanr(y_perm, oof_pred)
                if math.isfinite(float(r_perm)) and abs(float(r_perm)) >= obs_abs_r:
                    ge_count += 1
            metrics["permutation_p_value"] = round((ge_count + 1) / (n_permutations + 1), 5)

        try:
            configure_matplotlib()
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots(figsize=(5.5, 4.5))
            ax.scatter(y, oof_pred, s=28, alpha=0.8, color="#4F46E5", edgecolors="none")
            lo = float(min(np.min(y), np.min(oof_pred)))
            hi = float(max(np.max(y), np.max(oof_pred)))
            ax.plot([lo, hi], [lo, hi], ls="--", color="#9CA3AF", lw=1.0)
            ax.set_xlabel(f"Observed {target_col}")
            ax.set_ylabel(f"OOF Predicted {target_col}")
            ax.set_title(f"Patient-Grouped CV ({mode}; R2={r2:.3f}, r={float(sp_r):.3f})")
            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "mil_cv_performance.png"))
        except Exception:  # noqa: BLE001
            pass

    tables = [pred_tsv, imp_tsv, *([attention_tsv] if attention_tsv else [])]
    emit(
        {
            "status": "ok",
            "mode": mode,
            "task": task,
            "target_col": target_col,
            "n_slides": int(len(y)),
            "n_patients": int(len(np.unique(patients))),
            "n_splits": n_splits,
            "patient_leakage_verified": True,
            "n_features": len(feat_cols),
            "metrics": metrics,
            "top_features": imp_df.head(10).to_dict(orient="records"),
            "warnings": warnings,
            "tables": tables,
            "figures": figures,
        },
        tool="path_cohort_mil",
        skill=SKILL_NAME,
        input_path=primary_input,
        artifacts=[*tables, *figures],
        scientific_context={
            pred_tsv: {
                "entityType": "wsi_cohort_mil_predictions",
                "mode": mode,
                "task": task,
                "nSlides": int(len(y)),
                "nPatients": int(len(np.unique(patients))),
                "patientGroupedCV": True,
            }
        },
    )


if __name__ == "__main__":
    main()
