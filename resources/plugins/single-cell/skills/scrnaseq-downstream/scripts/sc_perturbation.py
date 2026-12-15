#!/usr/bin/env python3
"""sc_perturbation.py — Single-cell CRISPR/Perturb-seq analysis (Mixscape + E-distance).

Implements the scverse / Papalexi et al. (Nat Genet 2021) Mixscape workflow:
  1. Replicate-aware local control neighborhood subtraction (perturbation signature).
  2. Regularized LDA projection + 2-component Gaussian Mixture EM (control-anchored NP vs KO).
  3. Szekely-Rizzo Energy Distance (E-distance) permutation testing in PCA space + BH FDR.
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
from scipy.spatial.distance import cdist
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    bh_fdr,
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    info,
    load_adata,
    save_adata,
    save_fig,
)

TOOL_NAME = "sc_perturbation.py"


def _to_dense(mat: Any) -> np.ndarray:
    if sp.issparse(mat):
        return mat.toarray().astype(np.float64, copy=False)
    return np.asarray(mat, dtype=np.float64)


def _compute_pca(X: np.ndarray, n_pcs: int, rng: np.random.Generator) -> np.ndarray:
    """Compute centered PCA via SVD on top variable features when X_pca is absent."""
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    n_obs, n_vars = X.shape
    if n_obs < 3 or n_vars < 2:
        raise ValueError(f"Need >= 3 cells and >= 2 genes to compute PCA (got {n_obs} x {n_vars}).")
    k = max(2, min(n_pcs, n_obs - 1, n_vars))
    # Cap features to top 2000 most variable for speed
    if n_vars > 2000:
        vars_ = np.var(X, axis=0)
        top_idx = np.argsort(vars_)[::-1][:2000]
        Xm = X[:, top_idx]
    else:
        Xm = X
    Xc = Xm - np.mean(Xm, axis=0, keepdims=True)
    # Deterministic SVD
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    return (U[:, :k] * S[:k]).astype(np.float64)


def _energy_distance_from_dmat(D: np.ndarray, idx_x: np.ndarray, idx_y: np.ndarray) -> float:
    """Unbiased-style Szekely-Rizzo energy distance from a precomputed pairwise distance matrix."""
    nx = len(idx_x)
    ny = len(idx_y)
    if nx < 2 or ny < 2:
        return 0.0
    d_xy = float(np.mean(D[np.ix_(idx_x, idx_y)]))
    d_xx = float(np.sum(D[np.ix_(idx_x, idx_x)]) / (nx * (nx - 1)))
    d_yy = float(np.sum(D[np.ix_(idx_y, idx_y)]) / (ny * (ny - 1)))
    return max(0.0, 2.0 * d_xy - d_xx - d_yy)


def _e_distance_perm_test(
    X_pert: np.ndarray,
    X_ctrl: np.ndarray,
    n_perms: int,
    rng: np.random.Generator,
    max_cells: int = 400,
) -> tuple[float, float]:
    """Compute E-distance and empirical permutation p-value between perturbation and control."""
    if len(X_pert) > max_cells:
        X_pert = X_pert[rng.choice(len(X_pert), size=max_cells, replace=False)]
    if len(X_ctrl) > max_cells:
        X_ctrl = X_ctrl[rng.choice(len(X_ctrl), size=max_cells, replace=False)]
    nx = len(X_pert)
    ny = len(X_ctrl)
    if nx < 2 or ny < 2:
        return 0.0, 1.0
    Z = np.vstack([X_pert, X_ctrl])
    D = cdist(Z, Z, metric="euclidean")
    idx_x = np.arange(nx)
    idx_y = np.arange(nx, nx + ny)
    e_obs = _energy_distance_from_dmat(D, idx_x, idx_y)
    if n_perms <= 0:
        return e_obs, np.nan
    n_tot = nx + ny
    ge_count = 0
    for _ in range(n_perms):
        perm = rng.permutation(n_tot)
        e_p = _energy_distance_from_dmat(D, perm[:nx], perm[nx:])
        if e_p >= e_obs - 1e-12:
            ge_count += 1
    pval = (ge_count + 1.0) / (n_perms + 1.0)
    return e_obs, pval


def _fit_mixscape_gmm(
    scores_pert: np.ndarray,
    mu_ctrl: float,
    sd_ctrl: float,
    max_iter: int = 100,
    tol: float = 1e-6,
) -> tuple[np.ndarray, float, float, float]:
    """Fit 2-component 1D GMM with component 0 anchored to control (mu_ctrl, sd_ctrl).

    Returns (posterior_ko, mu_ko, sd_ko, pi_ko).
    """
    sd0 = max(float(sd_ctrl), 1e-4)
    mu0 = float(mu_ctrl)
    x = np.asarray(scores_pert, dtype=np.float64)
    if x.size < 4:
        return np.zeros_like(x), mu0, sd0, 0.0

    # Initialize KO component from upper tail of perturbation scores
    q75 = float(np.quantile(x, 0.75))
    mu1 = max(q75, mu0 + 0.5 * sd0)
    sd1 = max(float(np.std(x)), sd0)
    pi1 = 0.5

    post1 = np.zeros_like(x)
    for _ in range(max_iter):
        # E-step
        l0 = (1.0 - pi1) * norm.pdf(x, loc=mu0, scale=sd0)
        l1 = pi1 * norm.pdf(x, loc=mu1, scale=sd1)
        denom = l0 + l1 + 1e-300
        post1 = l1 / denom

        # M-step (component 0 remains fixed to NT control distribution)
        w1 = float(np.sum(post1))
        if w1 < 1e-6 or (x.size - w1) < 1e-6:
            break
        pi1_new = float(np.clip(w1 / x.size, 1e-4, 1.0 - 1e-4))
        mu1_new = float(np.sum(post1 * x) / w1)
        # Mixscape directional constraint: perturbed state shifts positively along LDA axis
        mu1_new = max(mu1_new, mu0 + 1e-4)
        var1_new = float(np.sum(post1 * (x - mu1_new) ** 2) / w1)
        sd1_new = max(np.sqrt(max(var1_new, 0.0)), 0.25 * sd0, 1e-4)

        if abs(mu1_new - mu1) < tol and abs(pi1_new - pi1) < tol:
            mu1, sd1, pi1 = mu1_new, sd1_new, pi1_new
            break
        mu1, sd1, pi1 = mu1_new, sd1_new, pi1_new

    # Recompute final posterior
    l0 = (1.0 - pi1) * norm.pdf(x, loc=mu0, scale=sd0)
    l1 = pi1 * norm.pdf(x, loc=mu1, scale=sd1)
    post1 = l1 / (l0 + l1 + 1e-300)
    return post1, mu1, sd1, pi1


def _oof_lda_scores(
    sig_p: np.ndarray,
    sig_ctrl: np.ndarray,
    rng: np.random.Generator,
    n_folds: int = 5,
) -> tuple[np.ndarray, np.ndarray]:
    """Out-of-fold regularized diagonal LDA projection to prevent in-sample null overfitting."""
    n_p = sig_p.shape[0]
    n_c = sig_ctrl.shape[0]
    k_folds = min(n_folds, max(2, n_p // 5), max(2, n_c // 5))
    perm_p = rng.permutation(n_p)
    perm_c = rng.permutation(n_c)
    folds_p = np.array_split(perm_p, k_folds)
    folds_c = np.array_split(perm_c, k_folds)

    s_pert = np.zeros(n_p, dtype=np.float64)
    s_ctrl = np.zeros(n_c, dtype=np.float64)
    d = sig_p.shape[1]
    for k in range(k_folds):
        val_p = folds_p[k]
        val_c = folds_c[k]
        tr_p = np.concatenate([folds_p[j] for j in range(k_folds) if j != k])
        tr_c = np.concatenate([folds_c[j] for j in range(k_folds) if j != k])
        mu_p = np.mean(sig_p[tr_p], axis=0)
        var_p = np.var(sig_p[tr_p], axis=0)
        mu_c = np.mean(sig_ctrl[tr_c], axis=0)
        var_c = np.var(sig_ctrl[tr_c], axis=0)
        w = (mu_p - mu_c) / (var_p + var_c + 1e-4)
        w_norm = float(np.linalg.norm(w))
        if w_norm < 1e-12:
            w = np.ones(d, dtype=np.float64) / np.sqrt(d)
        else:
            w = w / w_norm
        s_pert[val_p] = sig_p[val_p] @ w
        s_ctrl[val_c] = sig_ctrl[val_c] @ w
    return s_pert, s_ctrl


@click.command()
@click.option("--input", "input_path", required=True, type=click.Path(exists=True), help="Input .h5ad file.")
@click.option("--output", "output_path", default=None, type=str, help="Optional output .h5ad storing Mixscape classifications.")
@click.option("--output_dir", required=True, type=str, help="Output directory for TSV tables and PNG figure.")
@click.option("--pert_col", default="perturbation", show_default=True, type=str, help="obs column containing perturbation labels.")
@click.option("--control", "control_label", default="NT", show_default=True, type=str, help="Non-targeting control label in pert_col.")
@click.option("--split_by", default=None, type=str, help="Optional replicate/batch obs column for within-batch control subtraction.")
@click.option("--n_neighbors", default=20, show_default=True, type=int, help="Nearest control neighbors for Mixscape signature.")
@click.option("--n_pcs", default=20, show_default=True, type=int, help="Number of PCs for neighbor matching and E-distance.")
@click.option("--min_cells", default=15, show_default=True, type=int, help="Minimum cells per perturbation to evaluate.")
@click.option("--posterior_thresh", default=0.5, show_default=True, type=float, help="Mixscape posterior threshold for KO vs NP.")
@click.option("--n_perms", default=200, show_default=True, type=int, help="Permutations for E-distance p-value.")
@click.option("--seed", default=42, show_default=True, type=int, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    pert_col: str,
    control_label: str,
    split_by: str | None,
    n_neighbors: int,
    n_pcs: int,
    min_cells: int,
    posterior_thresh: float,
    n_perms: int,
    seed: int,
) -> None:
    if n_neighbors < 3:
        raise ValueError("--n_neighbors must be >= 3.")
    if n_pcs < 2:
        raise ValueError("--n_pcs must be >= 2.")
    if min_cells < 5:
        raise ValueError("--min_cells must be >= 5.")
    if not (0.0 < posterior_thresh < 1.0):
        raise ValueError("--posterior_thresh must be in (0, 1).")
    if n_perms < 0:
        raise ValueError("--n_perms must be >= 0.")

    rng = np.random.default_rng(seed)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = load_adata(input_path)
    if pert_col not in adata.obs.columns:
        raise ValueError(f"pert_col '{pert_col}' not found in adata.obs.")
    if split_by and split_by not in adata.obs.columns:
        raise ValueError(f"split_by '{split_by}' not found in adata.obs.")

    pert_series = adata.obs[pert_col].astype(str).str.strip()
    ctrl_mask = (pert_series == control_label).to_numpy()
    n_ctrl = int(ctrl_mask.sum())
    if n_ctrl < 10:
        raise ValueError(
            f"Control label '{control_label}' in '{pert_col}' has only {n_ctrl} cells (need >= 10)."
        )

    # Use PCA embedding if available, else compute on expression matrix
    if "X_pca" in adata.obsm and adata.obsm["X_pca"].shape[1] >= 2:
        X_pca = np.asarray(adata.obsm["X_pca"][:, : min(n_pcs, adata.obsm["X_pca"].shape[1])], dtype=np.float64)
        X_pca = np.nan_to_num(X_pca, nan=0.0, posinf=0.0, neginf=0.0)
        pca_src = "obsm[X_pca]"
        expr_src = "unused (obsm[X_pca])"
    else:
        expr_mat, expr_src = get_expression_matrix(adata)
        X_expr = _to_dense(expr_mat)
        X_pca = _compute_pca(X_expr, n_pcs=n_pcs, rng=rng)
        pca_src = "computed_svd"

    # Step 1: Replicate-aware Mixscape perturbation signature in PCA space
    X_sig = np.zeros_like(X_pca, dtype=np.float64)
    batches = (
        adata.obs[split_by].astype(str).str.strip().to_numpy()
        if split_by
        else np.full(adata.n_obs, "_all_", dtype=object)
    )
    warnings_list: list[str] = []
    for b in sorted(set(batches)):
        b_mask = batches == b
        b_ctrl_idx = np.where(b_mask & ctrl_mask)[0]
        b_all_idx = np.where(b_mask)[0]
        if len(b_ctrl_idx) < 4:
            # Fallback to global controls if a batch lacks sufficient control cells
            warnings_list.append(
                f"Batch '{b}' had only {len(b_ctrl_idx)} control cells; used global controls for signature subtraction."
            )
            b_ctrl_idx = np.where(ctrl_mask)[0]
        k_eff = min(n_neighbors, max(1, len(b_ctrl_idx) - 1))
        tree = cKDTree(X_pca[b_ctrl_idx])
        # Query k_eff + 1 so control cells can drop themselves
        q_k = min(len(b_ctrl_idx), k_eff + 1)
        _, nn_local = tree.query(X_pca[b_all_idx], k=q_k)
        if q_k == 1:
            nn_local = nn_local[:, None]
        for row_pos, cell_idx in enumerate(b_all_idx):
            nbrs = b_ctrl_idx[nn_local[row_pos]]
            if ctrl_mask[cell_idx]:
                nbrs = nbrs[nbrs != cell_idx]
            nbrs = nbrs[:k_eff]
            if len(nbrs) == 0:
                nbrs = b_ctrl_idx[:k_eff]
            X_sig[cell_idx] = X_pca[cell_idx] - np.mean(X_pca[nbrs], axis=0)

    # Step 2: Per-perturbation Mixscape classification & E-distance test
    unique_perts = sorted(p for p in set(pert_series) if p != control_label and p.lower() not in {"nan", "none", ""})
    mixscape_class = np.full(adata.n_obs, "Unassigned", dtype=object)
    mixscape_class[ctrl_mask] = control_label
    mixscape_post = np.full(adata.n_obs, np.nan, dtype=np.float64)
    mixscape_post[ctrl_mask] = 0.0
    mixscape_score = np.full(adata.n_obs, np.nan, dtype=np.float64)

    sig_ctrl = X_sig[ctrl_mask]
    pca_ctrl = X_pca[ctrl_mask]

    summary_rows: list[dict[str, Any]] = []
    skipped_perts: list[str] = []

    for pert in unique_perts:
        p_idx = np.where((pert_series == pert).to_numpy())[0]
        n_p = len(p_idx)
        if n_p < min_cells:
            skipped_perts.append(pert)
            continue

        sig_p = X_sig[p_idx]
        pca_p = X_pca[p_idx]

        # Out-of-fold regularized diagonal LDA projection (prevents in-sample null overfitting)
        s_pert, s_ctrl = _oof_lda_scores(sig_p, sig_ctrl, rng=rng)
        mu0 = float(np.mean(s_ctrl))
        sd0 = max(float(np.std(s_ctrl)), 1e-4)

        post_ko, mu1, sd1, pi1 = _fit_mixscape_gmm(s_pert, mu0, sd0)
        sep_z = (mu1 - mu0) / sd0

        # Guard against null collapse onto control component (require >= 2.33 SE one-sided OOF shift, p < 0.01)
        se_diff = float(
            np.sqrt(
                max(
                    float(np.var(s_pert, ddof=1)) / max(n_p, 1)
                    + float(np.var(s_ctrl, ddof=1)) / max(len(s_ctrl), 1),
                    1e-12,
                )
            )
        )
        mean_shift = float(np.mean(s_pert)) - mu0
        if sep_z < 0.50 or pi1 < 0.05 or mean_shift <= max(0.25 * sd0, 2.33 * se_diff):
            post_ko = np.zeros_like(post_ko)
            cls_p = np.full(n_p, "NP", dtype=object)
        else:
            cls_p = np.where(post_ko >= posterior_thresh, "KO", "NP")

        mixscape_class[p_idx] = cls_p
        mixscape_post[p_idx] = post_ko
        mixscape_score[p_idx] = s_pert

        n_ko = int(np.sum(cls_p == "KO"))
        n_np = int(n_p - n_ko)
        ko_frac = n_ko / float(n_p)

        # E-distance: use batch-corrected X_sig when --split_by is set to avoid batch-imbalance confounding
        e_pert_mat = sig_p if split_by else pca_p
        e_ctrl_mat = sig_ctrl if split_by else pca_ctrl
        e_all, e_pval = _e_distance_perm_test(e_pert_mat, e_ctrl_mat, n_perms=n_perms, rng=rng)
        # E-distance on KO-classified cells vs NT (when >= 5 KO cells)
        if n_ko >= 5:
            e_ko, _ = _e_distance_perm_test(e_pert_mat[cls_p == "KO"], e_ctrl_mat, n_perms=0, rng=rng)
        else:
            e_ko = np.nan

        summary_rows.append(
            {
                "perturbation": pert,
                "n_cells": n_p,
                "n_ko": n_ko,
                "n_np": n_np,
                "ko_fraction": round(ko_frac, 4),
                "e_distance": round(float(e_all), 4),
                "e_distance_ko": round(float(e_ko), 4) if np.isfinite(e_ko) else np.nan,
                "e_pvalue": float(e_pval),
                "lda_separation_z": round(float(sep_z), 4),
                "mean_posterior_ko": round(float(np.mean(post_ko)), 4),
            }
        )

    if not summary_rows:
        raise ValueError(
            f"No perturbations met --min_cells {min_cells} (skipped {len(skipped_perts)} perturbations)."
        )

    summary_df = pd.DataFrame(summary_rows)
    summary_df["e_fdr"] = bh_fdr(summary_df["e_pvalue"].to_numpy(dtype=np.float64))
    if n_perms == 0:
        warnings_list.append(
            "--n_perms=0: E-distance permutation p-values were skipped; status reflects Mixscape KO fraction only."
        )
        summary_df["status"] = np.where(
            (summary_df["e_distance"] > 0.0) & (summary_df["ko_fraction"] >= 0.10),
            "Active (untested_p)",
            "Weak/Null",
        )
    else:
        summary_df["status"] = np.where(
            (summary_df["e_fdr"] < 0.05) & (summary_df["ko_fraction"] >= 0.10),
            "Active",
            "Weak/Null",
        )
    summary_df = summary_df.sort_values(["e_fdr", "e_distance"], ascending=[True, False]).reset_index(drop=True)

    # Save tables
    summary_tsv = out_dir / "perturbation_summary.tsv"
    summary_df.to_csv(summary_tsv, sep="\t", index=False, encoding="utf-8")

    cells_df = pd.DataFrame(
        {
            "cell_id": adata.obs_names.astype(str),
            "perturbation": pert_series.to_numpy(),
            "mixscape_class": mixscape_class,
            "mixscape_posterior": np.round(mixscape_post, 6),
            "mixscape_lda_score": np.round(mixscape_score, 6),
        }
    )
    cells_tsv = out_dir / "mixscape_cell_classification.tsv"
    cells_df.to_csv(cells_tsv, sep="\t", index=False, encoding="utf-8")

    # Optionally write annotated AnnData
    if output_path:
        adata.obs["mixscape_class"] = pd.Categorical(mixscape_class)
        adata.obs["mixscape_posterior"] = mixscape_post
        adata.obs["mixscape_lda_score"] = mixscape_score
        adata.obsm["X_pert_sig"] = X_sig.astype(np.float32)
        save_adata(adata, output_path)

    # Publication-grade 2-panel figure
    configure_matplotlib()
    import matplotlib.pyplot as plt

    plot_df = summary_df.head(20).iloc[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, max(4.5, 0.35 * len(plot_df) + 1.8)))

    # Panel A: E-distance barplot
    ax0 = axes[0]
    colors_a = ["#cc503e" if str(st).startswith("Active") else "#94a3b8" for st in plot_df["status"]]
    ax0.barh(plot_df["perturbation"], plot_df["e_distance"], color=colors_a, edgecolor="black", linewidth=0.5)
    e_space_lbl = "Mixscape signature space" if split_by else "PCA space"
    ax0.set_xlabel(f"Energy Distance vs Control ({e_space_lbl})")
    ax0.set_title(f"A. Perturbation Strength (Top {len(plot_df)})")
    for idx_y, (_, row) in enumerate(plot_df.iterrows()):
        fdr_str = f"FDR={row['e_fdr']:.2g}" if np.isfinite(row["e_fdr"]) else "FDR=NA"
        ax0.text(row["e_distance"] + 0.02 * max(plot_df["e_distance"].max(), 1e-6), idx_y, fdr_str, va="center", fontsize=8)
    ax0.set_xlim(0, max(plot_df["e_distance"].max() * 1.28, 0.1))

    # Panel B: Mixscape KO vs NP stacked bar
    ax1 = axes[1]
    ko_pct = plot_df["ko_fraction"].to_numpy() * 100.0
    np_pct = 100.0 - ko_pct
    ax1.barh(plot_df["perturbation"], ko_pct, color="#1d6996", edgecolor="black", linewidth=0.5, label="Perturbed (KO)")
    ax1.barh(plot_df["perturbation"], np_pct, left=ko_pct, color="#cbd5e1", edgecolor="black", linewidth=0.5, label="Non-Perturbed (NP)")
    ax1.set_xlabel("Cells (%)")
    ax1.set_xlim(0, 100)
    ax1.set_title("B. Mixscape Classification (KO vs NP)")
    ax1.legend(loc="lower right", frameon=True, fontsize=8.5)

    fig.suptitle(f"Single-Cell Perturbation Analysis (Control: {control_label}, n_ctrl={n_ctrl})", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig_png = save_fig(fig, out_dir / "perturbation_overview.png")

    n_active = int(summary_df["status"].str.startswith("Active").sum())
    emit(
        {
            "tool": TOOL_NAME,
            "input": str(input_path),
            "output_h5ad": str(output_path) if output_path else None,
            "expression_source": expr_src,
            "pca_source": pca_src,
            "e_distance_space": "X_sig (batch-corrected)" if split_by else "X_pca",
            "pert_col": pert_col,
            "control_label": control_label,
            "split_by": split_by,
            "n_cells_total": int(adata.n_obs),
            "n_control_cells": n_ctrl,
            "n_perturbations_tested": int(len(summary_df)),
            "n_perturbations_skipped": int(len(skipped_perts)),
            "n_active_perturbations": n_active,
            "top_perturbations": summary_df.head(10).to_dict(orient="records"),
            "warnings": warnings_list,
            "tables": {
                "perturbation_summary": str(summary_tsv),
                "mixscape_cell_classification": str(cells_tsv),
            },
            "figures": [fig_png],
        },
        tool=TOOL_NAME,
        input_path=input_path,
        artifacts=[summary_tsv, cells_tsv, fig_png],
    )


if __name__ == "__main__":
    main()
