#!/usr/bin/env python3
"""Compute multi-modal spatial pathology-to-transcriptomics correlations with BH FDR."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    emit,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-morphology-features"
COORD_META_COLS = frozenset(
    {
        "x_um",
        "y_um",
        "x_px",
        "y_px",
        "src_x_orig",
        "src_y_orig",
        "level",
        "downsample",
        "tile_size_px",
        "mpp",
        "mpp_x",
        "mpp_y",
    }
)
NON_FEATURE_COLS = COORD_META_COLS | frozenset(
    {
        "spot_id",
        "tile_id",
        "barcode",
        "slide_id",
        "tile_path",
        "n_tiles_matched",
        "mean_tile_dist_um",
        "qc_pass",
        "qc_reasons",
    }
)


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaN entries safely."""
    out = np.full_like(pvals, np.nan, dtype=np.float64)
    finite_idx = np.where(np.isfinite(pvals))[0]
    m = len(finite_idx)
    if m == 0:
        return out
    p_fin = pvals[finite_idx]
    order = np.argsort(p_fin, kind="mergesort")
    ranked = p_fin[order]
    q = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    adj = np.empty(m, dtype=np.float64)
    adj[order] = q
    out[finite_idx] = adj
    return out


def _load_from_h5ad(h5ad_path: str, req_genes: list[str] | None) -> tuple[pd.DataFrame, pd.DataFrame]:
    import anndata as ad

    adata = ad.read_h5ad(h5ad_path)
    if "X_pathology" not in adata.obsm:
        raise ValueError(f"Input .h5ad lacks obsm['X_pathology']: {h5ad_path}")

    obs_ids = adata.obs_names.astype(str)
    if obs_ids.duplicated().any():
        raise ValueError(f"Input .h5ad has duplicate obs_names: {h5ad_path}")
    var_ids = adata.var_names.astype(str)
    if var_ids.duplicated().any():
        raise ValueError(f"Input .h5ad has duplicate var_names: {h5ad_path}")

    raw_p = adata.obsm["X_pathology"]
    p_mat = raw_p.toarray() if hasattr(raw_p, "toarray") else np.asarray(raw_p, dtype=np.float64)
    p_mat = np.asarray(p_mat, dtype=np.float64)
    if p_mat.ndim == 1:
        p_mat = p_mat[:, None]
    if p_mat.ndim != 2 or p_mat.shape[1] == 0:
        raise ValueError(f"obsm['X_pathology'] must be a non-empty 2D array (got shape {p_mat.shape})")

    spatial_uns = adata.uns.get("spatial")
    prov = (spatial_uns.get("pathology_provenance") if isinstance(spatial_uns, dict) else None) or {}
    p_names = [str(n) for n in prov.get("feature_names", [])]
    if len(p_names) != p_mat.shape[1] or len(set(p_names)) != len(p_names):
        p_names = [f"path_feat_{i}" for i in range(p_mat.shape[1])]
    path_df = pd.DataFrame(p_mat, index=obs_ids, columns=p_names)

    # Slice requested genes BEFORE densifying sparse X matrices
    if req_genes is not None:
        present = [g for g in req_genes if g in set(var_ids)]
        if not present:
            raise ValueError(f"None of the requested --genes were found in .h5ad: {', '.join(req_genes[:10])}")
        sub = adata[:, present]
        x_expr = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X, dtype=np.float64)
        expr_df = pd.DataFrame(np.asarray(x_expr, dtype=np.float64), index=obs_ids, columns=present)
    else:
        x_expr = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X, dtype=np.float64)
        expr_df = pd.DataFrame(np.asarray(x_expr, dtype=np.float64), index=obs_ids, columns=var_ids)
    return path_df, expr_df


def _load_from_tables(
    pathology_path: str,
    expression_path: str,
    req_genes: list[str] | None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    pdf = read_table(pathology_path)
    edf = read_table(expression_path)
    if pdf.empty or edf.empty:
        raise ValueError("Both --pathology and --expression tables must be non-empty")
    if pdf.columns.duplicated().any():
        raise ValueError(f"Duplicate column names in --pathology table: {pathology_path}")
    if edf.columns.duplicated().any():
        raise ValueError(f"Duplicate column names in --expression table: {expression_path}")

    def _find_id(df: pd.DataFrame) -> str:
        for cand in ("spot_id", "barcode", "obs_id", "tile_id"):
            if cand in df.columns:
                return cand
        return str(df.columns[0])

    pid = _find_id(pdf)
    eid = _find_id(edf)
    if pdf[pid].isna().any() or edf[eid].isna().any():
        raise ValueError("Spot ID column contains missing (NaN) values")
    pdf[pid] = pdf[pid].astype(str).str.strip()
    edf[eid] = edf[eid].astype(str).str.strip()
    if (pdf[pid] == "").any() or (edf[eid] == "").any():
        raise ValueError("Spot ID column contains empty strings")
    if pdf[pid].duplicated().any():
        raise ValueError(f"Duplicate spot IDs in pathology table column '{pid}'")
    if edf[eid].duplicated().any():
        raise ValueError(f"Duplicate spot IDs in expression table column '{eid}'")

    p_cols = [c for c in pdf.columns if c != pid and c not in NON_FEATURE_COLS and pd.api.types.is_numeric_dtype(pdf[c])]
    req_set = set(req_genes) if req_genes else set()
    e_cols = [
        c
        for c in edf.columns
        if c != eid
        and (c in req_set or c not in COORD_META_COLS)
        and pd.api.types.is_numeric_dtype(edf[c])
    ]
    if not p_cols:
        raise ValueError("No numeric pathology feature columns found in --pathology table")
    if not e_cols:
        raise ValueError("No numeric gene expression columns found in --expression table")

    path_df = pdf.set_index(pid)[p_cols].apply(pd.to_numeric, errors="coerce")
    expr_df = edf.set_index(eid)[e_cols].apply(pd.to_numeric, errors="coerce")
    return path_df, expr_df


@click.command()
@click.option("--output-dir", "--output_dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--h5ad", "h5ad_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--pathology", "pathology_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--expression", "expression_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--genes", "genes_arg", default=None, type=str)
@click.option("--top-genes", "--top_genes", "top_genes", default=50, type=int, show_default=True)
@click.option("--method", default="spearman", type=click.Choice(["spearman", "pearson"]), show_default=True)
@click.option("--min-spots", "--min_spots", "min_spots", default=10, type=int, show_default=True)
@click.option("--fdr-alpha", "--fdr_alpha", "fdr_alpha", default=0.05, type=float, show_default=True)
@handle_errors
def main(
    output_dir: str,
    h5ad_path: str | None,
    pathology_path: str | None,
    expression_path: str | None,
    genes_arg: str | None,
    top_genes: int,
    method: str,
    min_spots: int,
    fdr_alpha: float,
) -> None:
    if top_genes < 1:
        raise ValueError(f"--top-genes must be >= 1 (got {top_genes})")
    if min_spots < 3:
        raise ValueError(f"--min-spots must be >= 3 (got {min_spots})")
    if not math.isfinite(fdr_alpha) or not (0.0 < fdr_alpha <= 1.0):
        raise ValueError(f"--fdr-alpha must be a finite number in (0, 1] (got {fdr_alpha})")

    if h5ad_path and (pathology_path or expression_path):
        raise ValueError("Provide either --h5ad OR (--pathology and --expression), not both")

    req_genes: list[str] | None = None
    if genes_arg is not None:
        # Preserve order and deduplicate so BH FDR m is never inflated and pivot never crashes
        req_genes = list(dict.fromkeys(g.strip() for g in genes_arg.split(",") if g.strip()))
        if not req_genes:
            raise ValueError("--genes was provided but contained no valid gene names")

    if h5ad_path:
        path_df, expr_df = _load_from_h5ad(h5ad_path, req_genes=req_genes)
        primary_input = h5ad_path
    elif pathology_path and expression_path:
        path_df, expr_df = _load_from_tables(pathology_path, expression_path, req_genes=req_genes)
        primary_input = pathology_path
    else:
        raise ValueError("Must provide --h5ad OR both --pathology and --expression")

    n_path_in, n_expr_in = len(path_df), len(expr_df)
    shared = path_df.index.intersection(expr_df.index)
    if len(shared) < min_spots:
        raise ValueError(
            f"Only {len(shared)} shared spots between pathology and expression (min_spots={min_spots})"
        )
    path_df = path_df.loc[shared]
    expr_df = expr_df.loc[shared]

    warnings: list[str] = []
    min_side = min(n_path_in, n_expr_in)
    if min_side > 0 and (len(shared) / min_side) < 0.5:
        warnings.append(
            f"Low spot ID overlap between pathology ({n_path_in}) and expression ({n_expr_in}): "
            f"only {len(shared)} shared spots; check barcode suffix conventions (e.g., '-1')."
        )

    if req_genes is not None:
        selected_genes = [g for g in req_genes if g in expr_df.columns]
        missing_genes = [g for g in req_genes if g not in expr_df.columns]
        if not selected_genes:
            raise ValueError(f"None of the requested --genes were found in expression data: {', '.join(req_genes[:10])}")
        if missing_genes:
            warnings.append(
                f"{len(missing_genes)} requested gene(s) not found in expression data and skipped: "
                + ", ".join(missing_genes[:10])
            )
    else:
        variances = expr_df.var(axis=0, skipna=True).fillna(0.0)
        nonzero = variances[variances > 1e-12]
        selected_genes = nonzero.sort_values(ascending=False).head(top_genes).index.tolist()
        if not selected_genes:
            raise ValueError("All gene expression columns have zero variance across shared spots")

    rows: list[dict[str, Any]] = []
    for feat in path_df.columns:
        x = path_df[feat].to_numpy(dtype=np.float64)
        for gene in selected_genes:
            y = expr_df[gene].to_numpy(dtype=np.float64)
            mask = np.isfinite(x) & np.isfinite(y)
            n_ok = int(mask.sum())
            if n_ok < min_spots:
                continue
            xv = x[mask]
            yv = y[mask]
            if np.unique(xv).size < 2 or np.unique(yv).size < 2:
                continue
            if method == "spearman":
                r, p = stats.spearmanr(xv, yv)
            else:
                r, p = stats.pearsonr(xv, yv)
            if np.isfinite(r) and np.isfinite(p):
                rows.append(
                    {
                        "pathology_feature": str(feat),
                        "gene": str(gene),
                        "method": method,
                        "n_spots": n_ok,
                        "r": round(float(r), 6),
                        "p_value": float(p),
                    }
                )

    if not rows:
        raise ValueError("No valid non-constant pathology-gene pairs met --min-spots")

    res_df = pd.DataFrame(rows)
    res_df["q_value"] = _bh_fdr(res_df["p_value"].to_numpy(dtype=np.float64))
    res_df["significant"] = res_df["q_value"] <= fdr_alpha
    res_df = res_df.sort_values(["q_value", "p_value"], ascending=[True, True]).reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    corr_tsv = write_table(res_df, out_dir / "pathology_gene_correlations.tsv")

    figures: list[str] = []
    try:
        configure_matplotlib()
        import matplotlib.pyplot as plt

        top_g = (
            res_df.assign(abs_r=res_df["r"].abs())
            .groupby("gene")["abs_r"]
            .max()
            .sort_values(ascending=False)
            .head(20)
            .index.tolist()
        )
        sub_df = res_df[res_df["gene"].isin(top_g)]
        piv = sub_df.pivot(index="gene", columns="pathology_feature", values="r").loc[top_g]
        piv_sig = (
            sub_df.pivot(index="gene", columns="pathology_feature", values="significant")
            .reindex(index=piv.index, columns=piv.columns)
        )
        if not piv.empty:
            fig_w = max(5.5, 0.7 * piv.shape[1] + 2.5)
            fig_h = max(4.2, 0.35 * piv.shape[0] + 1.8)
            fig, ax = plt.subplots(figsize=(fig_w, fig_h))
            mat = piv.to_numpy(dtype=np.float64)
            cmap = plt.get_cmap("RdBu_r").copy()
            cmap.set_bad("#E5E7EB")
            im = ax.imshow(mat, cmap=cmap, vmin=-1.0, vmax=1.0, aspect="auto")
            if piv.size <= 200:
                sig_mat = piv_sig.eq(True).to_numpy(dtype=bool)
                for i in range(piv.shape[0]):
                    for j in range(piv.shape[1]):
                        if sig_mat[i, j]:
                            val = mat[i, j]
                            txt_color = "#FFFFFF" if (np.isfinite(val) and abs(val) > 0.55) else "#111827"
                            ax.text(j, i, "*", ha="center", va="center", color=txt_color, fontsize=10, fontweight="bold")
            ax.set_xticks(range(piv.shape[1]))
            ax.set_xticklabels(piv.columns, rotation=40, ha="right", fontsize=8.5)
            ax.set_yticks(range(piv.shape[0]))
            ax.set_yticklabels(piv.index, fontsize=8.5)
            ax.set_title(f"Spatial Pathology vs. Gene Expression ({method.title()} r; * FDR <= {fdr_alpha:g})")
            cbar = fig.colorbar(im, ax=ax, shrink=0.8)
            cbar.set_label(f"{method.title()} r")
            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "pathology_spatial_corr_heatmap.png"))
    except Exception:  # noqa: BLE001
        pass

    n_sig = int(res_df["significant"].sum())
    top_hits = res_df.head(10)[["pathology_feature", "gene", "r", "p_value", "q_value", "n_spots"]].to_dict(orient="records")

    emit(
        {
            "status": "ok",
            "method": method,
            "n_spots_shared": int(len(shared)),
            "n_pathology_features": int(path_df.shape[1]),
            "n_genes_tested": int(len(selected_genes)),
            "n_pairs_tested": int(len(res_df)),
            "fdr_alpha": fdr_alpha,
            "n_significant_pairs": n_sig,
            "top_associations": top_hits,
            "warnings": warnings,
            "tables": [corr_tsv],
            "figures": figures,
        },
        tool="path_spatial_corr",
        skill=SKILL_NAME,
        input_path=primary_input,
        artifacts=[corr_tsv, *figures],
        scientific_context={
            corr_tsv: {
                "entityType": "pathology_transcriptomics_correlations",
                "method": method,
                "nSpotsShared": int(len(shared)),
                "nSignificantPairs": n_sig,
                "fdrAlpha": fdr_alpha,
            }
        },
    )


if __name__ == "__main__":
    main()
