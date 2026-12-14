#!/usr/bin/env python3
"""sc_pseudobulk: Aggregate single-cell raw counts into sample-level pseudobulk matrices.

Produces `pseudobulk_counts.tsv` (`gene_id` first column, integer summed counts) and
`pseudobulk_samplesheet.tsv` compatible with bulk RNA-seq DE tools (DESeq2/edgeR/limma).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, infer_value_semantics, info, load_adata, sorted_levels


@click.command()
@click.option("--input", "input_path", required=True, help="Input .h5ad with raw counts layer.")
@click.option("--output_dir", required=True, help="Output directory for pseudobulk_counts.tsv and samplesheet.")
@click.option("--sample_col", required=True, help="obs column identifying biological replicates/samples.")
@click.option("--condition_col", default=None, help="Optional obs column for experimental condition.")
@click.option("--group_by", default=None, help="Optional cell_type/cluster column to aggregate per sample x cell_type.")
@click.option("--subset_value", default=None, help="Optional single cell_type/cluster value in group_by to extract.")
@click.option("--min_cells", type=int, default=10, show_default=True, help="Minimum cells per pseudobulk profile.")
@click.option("--min_counts", type=int, default=10, show_default=True, help="Minimum total counts across pseudobulk samples to keep a gene.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    sample_col: str,
    condition_col: str | None,
    group_by: str | None,
    subset_value: str | None,
    min_cells: int,
    min_counts: int,
) -> None:
    """Aggregate raw UMI counts into replicate-level pseudobulk count tables."""
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    if sample_col not in adata.obs.columns:
        raise ValueError(f"sample_col '{sample_col}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")
    if condition_col and condition_col not in adata.obs.columns:
        raise ValueError(f"condition_col '{condition_col}' not in adata.obs.")
    if group_by and group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    raw_mat = adata.layers["counts"] if "counts" in adata.layers else adata.X
    if "counts" not in adata.layers:
        sem = infer_value_semantics(raw_mat)
        if sem in ("scaled_or_centered", "log_normalized"):
            raise ValueError(
                f"sc_pseudobulk requires raw UMI counts (layers['counts'] or integer X), but detected '{sem}'."
            )
    if subset_value is not None:
        if not group_by:
            raise ValueError("--subset_value requires --group_by.")
        mask = adata.obs[group_by].astype(str).to_numpy() == str(subset_value)
        if not np.any(mask):
            raise ValueError(f"No cells matched {group_by}=={subset_value}.")
        adata = adata[mask, :].copy()
        raw_mat = adata.layers["counts"] if "counts" in adata.layers else adata.X
    if "counts" not in adata.layers:
        sem = infer_value_semantics(raw_mat)
        if sem in ("scaled_or_centered", "log_normalized"):
            raise ValueError(
                f"sc_pseudobulk requires raw UMI counts (layers['counts'] or integer X), but detected '{sem}'."
            )

    samples = adata.obs[sample_col].astype(str)
    if group_by and subset_value is None:
        groups = adata.obs[group_by].astype(str)
        pb_key = samples + "__" + groups
    else:
        groups = pd.Series([subset_value or "all"] * adata.n_obs, index=adata.obs_names)
        pb_key = samples

    pb_levels = sorted_levels(pb_key)
    counts_cols: dict[str, np.ndarray] = {}
    sheet_rows: list[dict] = []
    dropped_profiles: list[dict] = []

    for key in pb_levels:
        idx = np.flatnonzero(pb_key.to_numpy() == key)
        n_c = int(len(idx))
        if n_c < min_cells:
            dropped_profiles.append({"profile": key, "n_cells": n_c})
            continue
        sub = raw_mat[idx, :]
        col_sum = np.asarray(sub.sum(axis=0)).ravel()
        counts_cols[key] = np.rint(np.maximum(col_sum, 0.0)).astype(np.int64)
        row_info: dict = {
            "sample": key,
            "source_sample": str(samples.iloc[idx[0]]),
            "n_cells": n_c,
        }
        if group_by:
            row_info[group_by] = str(groups.iloc[idx[0]])
        if condition_col:
            conds = adata.obs[condition_col].iloc[idx].astype(str).unique().tolist()
            row_info["condition"] = conds[0] if len(conds) == 1 else "|".join(sorted(conds))
        sheet_rows.append(row_info)

    if not counts_cols:
        raise ValueError(f"No pseudobulk profiles met min_cells={min_cells}.")

    counts_df = pd.DataFrame(counts_cols, index=adata.var_names.astype(str))
    keep_genes = counts_df.sum(axis=1) >= min_counts
    counts_df = counts_df.loc[keep_genes].copy()
    counts_df.insert(0, "gene_id", counts_df.index)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    counts_path = out_dir / "pseudobulk_counts.tsv"
    sheet_path = out_dir / "pseudobulk_samplesheet.tsv"
    counts_df.to_csv(counts_path, sep="\t", index=False, encoding="utf-8")
    sheet_df = pd.DataFrame(sheet_rows)
    sheet_df.to_csv(sheet_path, sep="\t", index=False, encoding="utf-8")

    warnings: list[str] = []
    if condition_col and "condition" in sheet_df.columns:
        cond_counts = sheet_df["condition"].value_counts()
        low_rep = [str(k) for k, v in cond_counts.items() if int(v) < 2]
        if low_rep:
            warnings.append(
                f"Condition(s) {low_rep} have <2 biological replicates; DESeq2/edgeR require >=2 replicates per group."
            )

    sc_ctx = {
        str(counts_path): {
            "valueSemantics": "raw_counts",
            "sampleIds": list(counts_cols.keys()),
        }
    }
    result = {
        "input": input_path,
        "counts_table": str(counts_path),
        "samplesheet": str(sheet_path),
        "n_profiles": len(counts_cols),
        "n_genes": int(len(counts_df)),
        "dropped_profiles": dropped_profiles,
        "warnings": warnings,
        "wrapper_hint": {
            "recommended_wrapper": "local/modules/differential-expression-deseq2",
            "counts": str(counts_path),
            "samplesheet": str(sheet_path),
        },
        "tables": [str(counts_path), str(sheet_path)],
    }
    emit(result, tool="sc_pseudobulk", input_path=input_path, scientific_context=sc_ctx)


if __name__ == "__main__":
    main()
