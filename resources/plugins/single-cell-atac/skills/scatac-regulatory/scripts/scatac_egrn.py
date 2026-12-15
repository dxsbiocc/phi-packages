#!/usr/bin/env python3
"""scatac_egrn.py — Enhancer-driven Gene Regulatory Network (eGRN) inference & eRegulon scoring.

Connects cis peak-to-gene links (scatac_peak2gene.py), TF motif-to-peak matches
(scatac_motif.py / JASPAR / cisBP), and single-cell gene expression / gene activity
matrices into validated TF -> Enhancer -> Target Gene triplets (eGRNs), then scores
per-cell eRegulon activity and cell-type Regulon Specificity Scores (RSS).

Methodological References:
  1. Bravo Gonzalez-Blas C, De Winter S, Hulselmans G, et al.
     "SCENIC+: single-cell multiomic inference of enhancers and gene regulatory
     networks." Nature Methods 20:1355-1367 (2023). doi:10.1038/s41592-023-01938-4.
     -> TF -> Enhancer -> Target Gene triplet assembly, directional activator/repressor
        filtering, and cell-state eRegulon specificity scoring.
  2. Suo S, Zhu Q, Saadatpour A, Fei L, Guo G, Yuan GC.
     "Revealing the critical regulators of cell identity in the mouse cell atlas."
     Cell Reports 25(6):1436-1445 (2018). doi:10.1016/j.celrep.2018.10.045.
     -> Jensen-Shannon divergence Regulon Specificity Score (RSS = 1 - sqrt(JSD)).
  3. Kamimoto K, Stringa B, Hoffmann CM, et al.
     "Dissecting cell identity via network inference and in silico gene perturbation."
     Nature 614:742-751 (2023). doi:10.1038/s41586-022-05688-9.
     -> Enhancer-constrained TF-to-target regulatory edge filtering.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import t as student_t

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (  # noqa: E402
    bh_fdr,
    configure_matplotlib,
    emit,
    handle_errors,
    load_in_memory_adata,
    obs_to_pandas,
    save_fig,
    sorted_levels,
)

TOOL_NAME = "scatac_egrn.py"


def _read_delim_auto(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"File not found: {p}")
    raw = p.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    data_lines = [ln for ln in raw if ln.strip() and not ln.lstrip().startswith("#")]
    if not data_lines:
        raise ValueError(f"Input table is empty: {p}")
    sep = "\t" if "\t" in data_lines[0] else ","
    return pd.read_csv(p, sep=sep, comment="#", encoding="utf-8-sig")


def _detect_col(df: pd.DataFrame, candidates: tuple[str, ...], label: str) -> str:
    low_map = {c.lower().strip(): c for c in df.columns}
    for cand in candidates:
        if cand in low_map:
            return low_map[cand]
    raise ValueError(f"Could not find {label} column (tried {candidates}) in columns {list(df.columns)}.")


def _to_dense_col_slice(X: Any, col_idx: np.ndarray) -> np.ndarray:
    sub = X[:, col_idx]
    arr = sub.toarray().astype(np.float64) if sp.issparse(sub) else np.asarray(sub, dtype=np.float64)
    return np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)


def _pearson_pvals(X_tf: np.ndarray, X_gene: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized column-wise Pearson correlation and two-sided t-test p-value."""
    n = X_tf.shape[0]
    a = X_tf - np.mean(X_tf, axis=0, keepdims=True)
    b = X_gene - np.mean(X_gene, axis=0, keepdims=True)
    na = np.linalg.norm(a, axis=0)
    nb = np.linalg.norm(b, axis=0)
    denom = na * nb
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(denom > 1e-12, np.sum(a * b, axis=0) / denom, 0.0)
    r = np.clip(r, -1.0, 1.0)
    df = max(n - 2, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stat = np.where(np.abs(r) < 1.0 - 1e-12, r * np.sqrt(df / np.maximum(1.0 - r ** 2, 1e-12)), np.sign(r) * 1e6)
    pvals = 2.0 * student_t.sf(np.abs(t_stat), df=df)
    pvals = np.where(denom > 1e-12, pvals, 1.0)
    return r, pvals


def _normalize_peak_id(s: pd.Series) -> pd.Series:
    """Canonicalize genomic peak coordinates (chr1-100-200 -> chr1:100-200) for cross-tool joins."""
    cleaned = s.astype(str).str.strip()
    return cleaned.str.replace(r"^([A-Za-z0-9_.]+)-(\d+)-(\d+)$", r"\1:\2-\3", regex=True)


def _jsd_rss(activity_vec: np.ndarray, group_mask: np.ndarray) -> float:
    """Compute Suo et al. / SCENIC+ Regulon Specificity Score: 1 - sqrt(JSD(p, q))."""
    vec = np.nan_to_num(np.asarray(activity_vec, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    pos = np.maximum(vec - float(np.min(vec)), 0.0)
    s_p = float(np.sum(pos))
    s_q = float(np.sum(group_mask))
    if s_p <= 1e-12 or s_q <= 0.0:
        return 0.0
    p = pos / s_p
    q = group_mask.astype(np.float64) / s_q
    m = 0.5 * (p + q)
    # KL divergence in base-2 (so JSD in [0, 1])
    kl_pm = float(np.sum(np.where(p > 1e-15, p * np.log2(np.maximum(p, 1e-15) / np.maximum(m, 1e-15)), 0.0)))
    kl_qm = float(np.sum(np.where(q > 1e-15, q * np.log2(np.maximum(q, 1e-15) / np.maximum(m, 1e-15)), 0.0)))
    jsd = max(0.0, min(1.0, 0.5 * (kl_pm + kl_qm)))
    return float(1.0 - np.sqrt(jsd))


@click.command()
@click.option("--gene_matrix", required=True, type=click.Path(exists=True), help="Paired scRNA or scATAC gene-activity .h5ad.")
@click.option("--peak2gene", required=True, type=click.Path(exists=True), help="Peak-to-gene links TSV/CSV (peak, gene, r, fdr).")
@click.option("--motif_matches", required=True, type=click.Path(exists=True), help="Peak-to-TF motif matches TSV/CSV (peak, tf/motif).")
@click.option("--output_dir", required=True, type=str, help="Output directory for eGRN tables and overview figure.")
@click.option("--output", "output_path", default=None, type=str, help="Optional output .h5ad storing obsm['X_eregulon'].")
@click.option("--group_by", default="cell_type", show_default=True, type=str, help="Cell-type or cluster column in gene_matrix.obs.")
@click.option("--min_p2g_r", default=0.2, show_default=True, type=float, help="Minimum |r| for enhancer-to-gene links.")
@click.option("--max_p2g_fdr", default=0.05, show_default=True, type=float, help="Maximum FDR for enhancer-to-gene links.")
@click.option("--min_tf_r", default=0.15, show_default=True, type=float, help="Minimum |r| for TF-to-target co-expression.")
@click.option("--max_tf_fdr", default=0.05, show_default=True, type=float, help="Maximum BH FDR for TF-to-target correlation.")
@click.option("--min_targets", default=5, show_default=True, type=int, help="Minimum target genes per eRegulon.")
@click.option("--allow_repressors", default=True, type=bool, show_default=True, help="Retain negative TF->gene edges as repressor (-) eRegulons.")
@handle_errors
def main(
    gene_matrix: str,
    peak2gene: str,
    motif_matches: str,
    output_dir: str,
    output_path: str | None,
    group_by: str,
    min_p2g_r: float,
    max_p2g_fdr: float,
    min_tf_r: float,
    max_tf_fdr: float,
    min_targets: int,
    allow_repressors: bool,
) -> None:
    if not (0.0 <= min_p2g_r < 1.0):
        raise ValueError("--min_p2g_r must be in [0, 1).")
    if not (0.0 < max_p2g_fdr <= 1.0):
        raise ValueError("--max_p2g_fdr must be in (0, 1].")
    if not (0.0 <= min_tf_r < 1.0):
        raise ValueError("--min_tf_r must be in [0, 1).")
    if not (0.0 < max_tf_fdr <= 1.0):
        raise ValueError("--max_tf_fdr must be in (0, 1].")
    if min_targets < 2:
        raise ValueError("--min_targets must be >= 2.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = load_in_memory_adata(gene_matrix)
    if adata.n_obs < 10:
        raise ValueError(f"Need >= 10 cells in --gene_matrix (got {adata.n_obs}).")
    obs_df = obs_to_pandas(adata)
    has_group = group_by in obs_df.columns
    warnings_list: list[str] = []
    if not has_group:
        warnings_list.append(
            f"group_by column '{group_by}' not found in gene_matrix.obs; skipped cell-type RSS scoring."
        )

    # 1. Load & filter peak-to-gene links
    p2g_raw = _read_delim_auto(peak2gene)
    p2g_peak_col = _detect_col(p2g_raw, ("peak", "region", "enhancer", "cre"), "peak")
    p2g_gene_col = _detect_col(p2g_raw, ("gene", "target_gene", "symbol", "target"), "gene")
    p2g_r_col = _detect_col(p2g_raw, ("r", "cor", "corr", "correlation", "p2g_r"), "correlation")
    p2g_fdr_col = next(
        (c for c in p2g_raw.columns if c.lower().strip() in {"fdr", "padj", "qval", "q_value", "p_adj"}),
        None,
    )

    _bad_str = {"", "nan", "none", "na", "null"}
    p2g_valid = p2g_raw[p2g_peak_col].notna() & p2g_raw[p2g_gene_col].notna()
    p2g_raw = p2g_raw.loc[p2g_valid]
    p2g = pd.DataFrame(
        {
            "peak": _normalize_peak_id(p2g_raw[p2g_peak_col]),
            "gene": p2g_raw[p2g_gene_col].astype(str).str.strip(),
            "p2g_r": pd.to_numeric(p2g_raw[p2g_r_col], errors="coerce"),
            "p2g_fdr": pd.to_numeric(p2g_raw[p2g_fdr_col], errors="coerce") if p2g_fdr_col else 0.0,
        }
    ).dropna(subset=["p2g_r", "p2g_fdr"])
    p2g = p2g[~p2g["peak"].str.lower().isin(_bad_str) & ~p2g["gene"].str.lower().isin(_bad_str)]
    p2g = p2g[(p2g["p2g_r"].abs() >= min_p2g_r) & (p2g["p2g_fdr"] <= max_p2g_fdr)].copy()
    if p2g.empty:
        raise ValueError("No peak-to-gene links passed --min_p2g_r and --max_p2g_fdr filters.")

    # 2. Load motif-to-peak matches
    mp_raw = _read_delim_auto(motif_matches)
    mp_peak_col = _detect_col(mp_raw, ("peak", "region", "enhancer", "cre"), "peak")
    mp_tf_col = _detect_col(mp_raw, ("tf", "motif", "regulator", "gene", "factor"), "TF/motif")
    mp_score_col = next(
        (c for c in mp_raw.columns if c.lower().strip() in {"score", "motif_score", "log_odds", "binding_score"}),
        None,
    )
    mp_valid = mp_raw[mp_peak_col].notna() & mp_raw[mp_tf_col].notna()
    mp_raw = mp_raw.loc[mp_valid]
    mp = pd.DataFrame(
        {
            "peak": _normalize_peak_id(mp_raw[mp_peak_col]),
            "tf": mp_raw[mp_tf_col].astype(str).str.strip(),
            "motif_score": pd.to_numeric(mp_raw[mp_score_col], errors="coerce").fillna(1.0) if mp_score_col else 1.0,
        }
    )
    mp = mp[~mp["peak"].str.lower().isin(_bad_str) & ~mp["tf"].str.lower().isin(_bad_str)]
    # Normalize motif labels like "STAT1_MA0137.3" or "MA0137.3(STAT1)" -> "STAT1"
    var_names = pd.Index(adata.var_names.astype(str))
    var_upper_map = {g.upper(): g for g in var_names}

    def _resolve_gene(name: str) -> str | None:
        raw = str(name).strip()
        if not raw:
            return None
        if raw in var_names:
            return raw
        u = raw.upper()
        if u in var_upper_map:
            return var_upper_map[u]
        # Handle JASPAR/CIS-BP/HOMER motif IDs in either order:
        # e.g. "MA0137.3::STAT1", "MA0137.3(STAT1)", "MA0137.3_STAT1", "STAT1_MA0137.3", "JUN::FOS", "GATA3(var.2)"
        candidates: list[str] = []
        for tok in re.split(r"::|\s+|/|;|[()]", raw):
            t = tok.strip()
            if not t:
                continue
            candidates.append(t)
            if "_" in t:
                parts = [p for p in t.split("_") if p]
                cleaned = [p for p in parts if not re.match(r"^(?:MA\d+(?:\.\d+)?|M\d+(?:\.\d+)?)$", p, re.I)]
                if cleaned:
                    candidates.append("_".join(cleaned))
                    candidates.append(cleaned[0])
                candidates.append(parts[0])
                candidates.append(parts[-1])
        for cand in candidates:
            if cand in var_names:
                return cand
            cu = cand.upper()
            if cu in var_upper_map:
                return var_upper_map[cu]
        return None

    mp["tf_gene"] = mp["tf"].map(_resolve_gene)
    mp = mp.dropna(subset=["tf_gene"]).sort_values("motif_score", ascending=False).drop_duplicates(subset=["peak", "tf_gene"], keep="first")
    p2g["target_gene"] = p2g["gene"].map(_resolve_gene)
    p2g = p2g.dropna(subset=["target_gene"]).assign(_abs_r=lambda d: d["p2g_r"].abs()).sort_values("_abs_r", ascending=False).drop_duplicates(subset=["peak", "target_gene"], keep="first").drop(columns=["_abs_r"])

    # 3. Assemble candidate TF -> Enhancer -> Target Gene triplets
    triplets = mp.merge(p2g, on="peak", how="inner")
    # Exclude self-loops (TF -> same gene) for cleaner eRegulon scoring
    triplets = triplets[triplets["tf_gene"] != triplets["target_gene"]].copy()
    if triplets.empty:
        raise ValueError(
            "Zero candidate TF->Enhancer->Gene triplets overlapped between motif_matches, peak2gene, and gene_matrix."
        )

    # Deduplicate (tf_gene, target_gene) for vectorized correlation testing
    pairs = triplets[["tf_gene", "target_gene"]].drop_duplicates().reset_index(drop=True)
    needed_genes = sorted(set(pairs["tf_gene"]).union(set(pairs["target_gene"])))
    gene_to_local = {g: i for i, g in enumerate(needed_genes)}
    gene_indices = var_names.get_indexer(needed_genes)
    X_sub = _to_dense_col_slice(adata.X, gene_indices)

    tf_cols = np.array([gene_to_local[g] for g in pairs["tf_gene"]], dtype=np.int64)
    tg_cols = np.array([gene_to_local[g] for g in pairs["target_gene"]], dtype=np.int64)
    tf_r, tf_p = _pearson_pvals(X_sub[:, tf_cols], X_sub[:, tg_cols])
    pairs["tf_gene_r"] = tf_r
    pairs["tf_gene_pvalue"] = tf_p
    pairs["tf_gene_fdr"] = bh_fdr(tf_p)

    triplets = triplets.merge(pairs, on=["tf_gene", "target_gene"], how="left")
    if allow_repressors:
        keep_t = (triplets["tf_gene_r"].abs() >= min_tf_r) & (triplets["tf_gene_fdr"] <= max_tf_fdr)
    else:
        keep_t = (triplets["tf_gene_r"] >= min_tf_r) & (triplets["tf_gene_fdr"] <= max_tf_fdr)
    triplets = triplets[keep_t].copy()
    if triplets.empty:
        raise ValueError(
            f"No eGRN triplets passed TF-target co-expression filter (|r| >= {min_tf_r}, FDR <= {max_tf_fdr})."
        )

    triplets["mode"] = np.where(triplets["tf_gene_r"] >= 0, "Activator", "Repressor")
    triplets["eregulon"] = triplets["tf_gene"] + np.where(triplets["tf_gene_r"] >= 0, "_(+)", "_(-)")
    triplets["triplet_score"] = np.round(triplets["tf_gene_r"].abs() * triplets["p2g_r"].abs(), 5)
    triplets = triplets.sort_values(["eregulon", "triplet_score"], ascending=[True, False]).reset_index(drop=True)

    # 4. Aggregate into eRegulons meeting min_targets & compute per-cell activity scores
    # Pre-standardize all needed target genes across cells
    mu_g = np.mean(X_sub, axis=0)
    sd_g = np.std(X_sub, axis=0)
    sd_g = np.where(sd_g > 1e-8, sd_g, 1.0)
    Z_sub = (X_sub - mu_g[None, :]) / sd_g[None, :]
    # Compute cell-level background z-mean from a broad deterministic gene panel (up to 500 genes)
    # so target genes of a dominant regulon do not distort the background baseline.
    n_total_vars = int(adata.n_vars)
    if n_total_vars <= 500:
        bg_idx = np.arange(n_total_vars, dtype=np.int64)
    else:
        bg_idx = np.linspace(0, n_total_vars - 1, 500, dtype=np.int64)
    X_bg = _to_dense_col_slice(adata.X, bg_idx)
    mu_bg = np.mean(X_bg, axis=0)
    sd_bg = np.std(X_bg, axis=0)
    valid_bg = sd_bg > 1e-8
    if np.any(valid_bg):
        Z_bg = (X_bg[:, valid_bg] - mu_bg[None, valid_bg]) / sd_bg[None, valid_bg]
        bg_cell_mean = np.mean(Z_bg, axis=1)
    else:
        bg_cell_mean = np.zeros(X_sub.shape[0], dtype=np.float64)

    ereg_summary_rows: list[dict[str, Any]] = []
    ereg_scores: dict[str, np.ndarray] = {}

    for ereg_name, grp_t in triplets.groupby("eregulon", sort=True):
        # Unique target genes with max triplet weight
        tg_weights = grp_t.groupby("target_gene")["triplet_score"].max()
        if len(tg_weights) < min_targets:
            continue
        t_idx = np.array([gene_to_local[g] for g in tg_weights.index], dtype=np.int64)
        w = tg_weights.to_numpy(dtype=np.float64)
        w_sum = float(np.sum(w))
        if w_sum <= 1e-12:
            w = np.ones_like(w) / len(w)
        else:
            w = w / w_sum
        # Weighted z-score regulatory activity minus background expression shift.
        # For Repressor (-) eRegulons, active TF repression corresponds to lower target expression,
        # so flip sign so higher activity uniformly reflects stronger TF regulatory engagement.
        mode_str = str(grp_t["mode"].iloc[0])
        mode_sign = -1.0 if mode_str == "Repressor" else 1.0
        score_vec = mode_sign * ((Z_sub[:, t_idx] @ w) - bg_cell_mean)
        ereg_scores[str(ereg_name)] = score_vec
        ereg_summary_rows.append(
            {
                "eregulon": str(ereg_name),
                "tf": str(grp_t["tf_gene"].iloc[0]),
                "mode": str(grp_t["mode"].iloc[0]),
                "n_targets": int(len(tg_weights)),
                "n_enhancers": int(grp_t["peak"].nunique()),
                "n_triplets": int(len(grp_t)),
                "mean_tf_gene_r": round(float(grp_t["tf_gene_r"].mean()), 4),
                "mean_p2g_r": round(float(grp_t["p2g_r"].mean()), 4),
                "mean_triplet_score": round(float(grp_t["triplet_score"].mean()), 4),
                "activity_sd": round(float(np.std(score_vec, ddof=1)) if score_vec.size > 1 else 0.0, 4),
            }
        )

    if not ereg_summary_rows:
        raise ValueError(
            f"No eRegulons met --min_targets {min_targets} (try lowering --min_targets or --min_tf_r)."
        )

    ereg_df = pd.DataFrame(ereg_summary_rows).sort_values(["n_targets", "mean_triplet_score"], ascending=[False, False]).reset_index(drop=True)
    # Retain only triplets belonging to kept eRegulons
    kept_ereg_set = set(ereg_df["eregulon"])
    triplets = triplets[triplets["eregulon"].isin(kept_ereg_set)].reset_index(drop=True)

    ereg_names = ereg_df["eregulon"].tolist()
    X_ereg = np.column_stack([ereg_scores[nm] for nm in ereg_names])

    # 5. Cell-type Regulon Specificity Score (RSS)
    rss_rows: list[dict[str, Any]] = []
    if has_group:
        raw_grp = obs_df[group_by]
        valid_grp = raw_grp.notna()
        grp_ser = raw_grp.astype(str).str.strip()
        valid_grp = valid_grp & ~grp_ser.str.lower().isin(_bad_str)
        groups = sorted_levels(grp_ser.loc[valid_grp])
        for g in groups:
            gm = (valid_grp & (grp_ser == g)).to_numpy()
            if int(gm.sum()) < 2:
                continue
            for col_i, nm in enumerate(ereg_names):
                vec = X_ereg[:, col_i]
                rss_rows.append(
                    {
                        group_by: g,
                        "eregulon": nm,
                        "n_cells": int(gm.sum()),
                        "mean_activity": round(float(np.mean(vec[gm])), 4),
                        "rss": round(_jsd_rss(vec, gm), 4),
                    }
                )
    rss_df = pd.DataFrame(rss_rows)
    if not rss_df.empty:
        rss_df = rss_df.sort_values([group_by, "rss"], ascending=[True, False]).reset_index(drop=True)

    # Save tables
    triplets_tsv = out_dir / "egrn_triplets.tsv"
    ereg_tsv = out_dir / "eregulon_summary.tsv"
    rss_tsv = out_dir / "eregulon_celltype_rss.tsv"
    triplets.to_csv(triplets_tsv, sep="\t", index=False, encoding="utf-8")
    ereg_df.to_csv(ereg_tsv, sep="\t", index=False, encoding="utf-8")
    rss_df.to_csv(rss_tsv, sep="\t", index=False, encoding="utf-8")

    if output_path:
        adata.obsm["X_eregulon"] = X_ereg.astype(np.float32)
        adata.uns["eregulon_names"] = ereg_names
        out_p = Path(output_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(str(out_p))

    # 6. Publication-grade 2-panel figure
    configure_matplotlib()
    import matplotlib.pyplot as plt

    top_n = min(15, len(ereg_df))
    top_eregs = ereg_df.head(top_n)

    fig, axes = plt.subplots(1, 2, figsize=(13.2, max(4.6, 0.36 * top_n + 1.8)))

    # Panel A: Cell-type x eRegulon mean activity heatmap (or activity distribution if no group_by)
    ax0 = axes[0]
    if not rss_df.empty:
        piv = rss_df[rss_df["eregulon"].isin(top_eregs["eregulon"])].pivot(
            index="eregulon", columns=group_by, values="mean_activity"
        ).reindex(top_eregs["eregulon"])
        mat_p = np.nan_to_num(piv.to_numpy(dtype=np.float64), nan=0.0)
        vmax = max(0.5, float(np.max(np.abs(mat_p))))
        im = ax0.imshow(mat_p, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        ax0.set_yticks(np.arange(len(piv.index)))
        ax0.set_yticklabels(piv.index.tolist(), fontsize=8.5)
        ax0.set_xticks(np.arange(len(piv.columns)))
        ax0.set_xticklabels(piv.columns.tolist(), fontsize=8.5, rotation=35, ha="right")
        ax0.set_title(f"A. Mean eRegulon Activity by {group_by}")
        fig.colorbar(im, ax=ax0, fraction=0.035, pad=0.03, label="Mean Z-Activity")
    else:
        ax0.barh(top_eregs["eregulon"][::-1], top_eregs["mean_triplet_score"][::-1], color="#1d6996", edgecolor="black", linewidth=0.5)
        ax0.set_xlabel("Mean Triplet Score (|r_TF| * |r_P2G|)")
        ax0.set_title("A. Top eRegulons by Regulatory Strength")

    # Panel B: Target genes & enhancers per eRegulon
    ax1 = axes[1]
    rev_df = top_eregs.iloc[::-1]
    cols_b = ["#cc503e" if m == "Activator" else "#1d6996" for m in rev_df["mode"]]
    ax1.barh(rev_df["eregulon"], rev_df["n_targets"], color=cols_b, edgecolor="black", linewidth=0.5)
    for y_i, (_, row) in enumerate(rev_df.iterrows()):
        ax1.text(
            row["n_targets"] + max(0.25, 0.02 * rev_df["n_targets"].max()),
            y_i,
            f"{int(row['n_targets'])}g / {int(row['n_enhancers'])}e",
            va="center",
            fontsize=8,
        )
    ax1.set_xlim(0, max(rev_df["n_targets"].max() * 1.32, 5))
    ax1.set_xlabel("Regulated Target Genes (g = genes, e = enhancers)")
    ax1.set_title("B. Top eRegulon Size (Red=Activator, Blue=Repressor)")

    fig.suptitle(f"Enhancer-Driven Gene Regulatory Networks ({len(ereg_df)} eRegulons, {len(triplets)} Triplets)", fontweight="bold", y=1.01)
    fig.tight_layout()
    fig_png = save_fig(fig, out_dir / "scatac_egrn_overview.png")

    emit(
        {
            "tool": TOOL_NAME,
            "gene_matrix": str(gene_matrix),
            "peak2gene": str(peak2gene),
            "motif_matches": str(motif_matches),
            "output_h5ad": str(output_path) if output_path else None,
            "group_by": group_by if has_group else None,
            "n_cells": int(adata.n_obs),
            "n_triplets_validated": int(len(triplets)),
            "n_eregulons": int(len(ereg_df)),
            "n_activators": int((ereg_df["mode"] == "Activator").sum()),
            "n_repressors": int((ereg_df["mode"] == "Repressor").sum()),
            "top_eregulons": ereg_df.head(10).to_dict(orient="records"),
            "warnings": warnings_list,
            "tables": {
                "egrn_triplets": str(triplets_tsv),
                "eregulon_summary": str(ereg_tsv),
                "eregulon_celltype_rss": str(rss_tsv),
            },
            "figures": [fig_png],
        },
        tool=TOOL_NAME,
        input_path=gene_matrix,
        artifacts=[triplets_tsv, ereg_tsv, rss_tsv, fig_png],
    )


if __name__ == "__main__":
    main()
