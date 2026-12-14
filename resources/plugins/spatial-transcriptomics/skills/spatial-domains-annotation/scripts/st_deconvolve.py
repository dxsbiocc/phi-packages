#!/usr/bin/env python3
"""st_deconvolve: NNLS cell-type deconvolution of multi-cellular spatial spots using an scRNA-seq reference."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.optimize import nnls

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    infer_value_semantics,
    info,
    load_spatial_adata,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input spatial .h5ad (e.g. Visium/Stereo-seq spots).")
@click.option("--reference", "ref_path", required=True, help="Annotated scRNA-seq reference .h5ad.")
@click.option("--ref_label_col", default="cell_type", show_default=True, help="Cell-type column in reference obs.")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad storing obsm['deconv_proportions'] and dominant_cell_type.")
@click.option("--output_dir", required=True, help="Output directory for proportion table and dominant cell-type map.")
@click.option("--n_top_genes", type=int, default=1000, show_default=True, help="Top variable shared genes used to build signature matrix.")
@handle_errors
def main(
    input_path: str,
    ref_path: str,
    ref_label_col: str,
    output_path: str | None,
    output_dir: str,
    n_top_genes: int,
) -> None:
    """Estimate cell-type proportions per spatial spot via Non-Negative Least Squares (NNLS)."""
    import scanpy as sc

    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    with redirect_to_stderr():
        ref = sc.read_h5ad(ref_path)
    if ref_label_col not in ref.obs.columns:
        raise ValueError(f"ref_label_col '{ref_label_col}' not in reference adata.obs.")

    sp_mat, sp_src = get_expression_matrix(adata)
    rf_mat, rf_src = get_expression_matrix(ref)
    if (sp_src == "X" and infer_value_semantics(sp_mat) == "scaled_or_centered") or (
        rf_src == "X" and infer_value_semantics(rf_mat) == "scaled_or_centered"
    ):
        raise ValueError("st_deconvolve requires non-negative (counts or lognorm) expression, not scaled Z-scores.")

    shared = adata.var_names.intersection(ref.var_names)
    if len(shared) < 30:
        raise ValueError(f"Only {len(shared)} shared genes between spatial and scRNA reference (<30).")

    sp_idx = adata.var_names.get_indexer(shared)
    rf_idx = ref.var_names.get_indexer(shared)
    X_sp = sp_mat[:, sp_idx].toarray().astype(np.float64) if hasattr(sp_mat, "toarray") else np.asarray(sp_mat[:, sp_idx], dtype=np.float64)
    X_rf = rf_mat[:, rf_idx].toarray().astype(np.float64) if hasattr(rf_mat, "toarray") else np.asarray(rf_mat[:, rf_idx], dtype=np.float64)
    X_sp = np.maximum(X_sp, 0.0)
    X_rf = np.maximum(X_rf, 0.0)

    # Select top informative genes by variance in reference
    g_var = np.var(X_rf, axis=0)
    keep_g = np.argsort(g_var)[::-1][: min(n_top_genes, len(shared))]
    X_sp = X_sp[:, keep_g]
    X_rf = X_rf[:, keep_g]

    cts = sorted_levels(ref.obs[ref_label_col])
    if len(cts) < 2:
        raise ValueError(f"Reference '{ref_label_col}' needs >= 2 cell types.")
    rf_labels = ref.obs[ref_label_col].astype(str).to_numpy()
    sig_mat = np.column_stack([X_rf[rf_labels == ct].mean(axis=0) for ct in cts])

    info(f"Running NNLS deconvolution across {adata.n_obs} spots and {len(cts)} cell types ({len(keep_g)} genes)")
    props = np.zeros((adata.n_obs, len(cts)), dtype=np.float64)
    for i in range(adata.n_obs):
        w, _ = nnls(sig_mat, X_sp[i])
        s = float(w.sum())
        props[i] = w / s if s > 1e-12 else (1.0 / len(cts))

    prop_df = pd.DataFrame(props, index=adata.obs_names.astype(str), columns=cts)
    dominant = prop_df.idxmax(axis=1)
    adata.obsm["deconv_proportions"] = props.astype(np.float32)
    adata.uns["deconv_cell_types"] = cts
    adata.obs["dominant_cell_type"] = dominant.astype(str).astype("category")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_p = out_dir / "st_deconvolution_proportions.tsv"
    prop_df.to_csv(tbl_p, sep="\t", encoding="utf-8")

    figures: list[str] = []
    if "spatial" in adata.obsm:
        figures.append(plot_spatial_scatter(adata, "dominant_cell_type", out_dir / "spatial_dominant_celltype.png", "Dominant Cell Type (NNLS)"))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "reference": ref_path,
        "output": saved,
        "n_spots": int(adata.n_obs),
        "n_shared_genes_used": int(len(keep_g)),
        "cell_types": cts,
        "mean_proportions": {ct: round(float(prop_df[ct].mean()), 4) for ct in cts},
        "figures": figures,
        "tables": [str(tbl_p)],
    }
    emit(result, tool="st_deconvolve", input_path=input_path)


if __name__ == "__main__":
    main()
