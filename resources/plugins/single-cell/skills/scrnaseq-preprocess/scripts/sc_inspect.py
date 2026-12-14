#!/usr/bin/env python3
"""sc_inspect: Inspect an AnnData (.h5ad), 10x matrix, loom, or count table."""

from __future__ import annotations

import os
import sys

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, infer_value_semantics, info, load_adata, save_adata


def _summarize_obs_columns(adata) -> list[dict]:
    cols = []
    for col in adata.obs.columns:
        ser = adata.obs[col]
        dtype = str(ser.dtype)
        n_unique = int(ser.nunique(dropna=True))
        n_missing = int(ser.isna().sum())
        entry = {
            "name": str(col),
            "dtype": dtype,
            "n_unique": n_unique,
            "n_missing": n_missing,
        }
        if n_unique <= 20 and not pd.api.types.is_float_dtype(ser.dtype):
            vc = ser.astype(str).value_counts().head(10)
            entry["top_values"] = {str(k): int(v) for k, v in vc.items()}
        elif pd.api.types.is_numeric_dtype(ser.dtype):
            vals = ser.dropna().to_numpy(dtype=np.float64)
            if vals.size:
                entry["range"] = [round(float(np.min(vals)), 4), round(float(np.max(vals)), 4)]
        cols.append(entry)
    return cols


def _ready_steps(adata) -> list[str]:
    steps = ["sc_qc"]
    if "counts" in adata.layers or infer_value_semantics(adata.X) == "raw_counts":
        steps.append("sc_dimred")
    if "X_pca" in adata.obsm:
        steps.extend(["sc_integrate", "sc_cluster"])
    if "neighbors" in adata.uns:
        steps.append("sc_trajectory")
    has_clusters = any(
        c.startswith(("leiden", "louvain")) or c in ("cluster", "clusters", "cell_type", "celltype")
        for c in adata.obs.columns
    )
    if has_clusters:
        steps.extend(["sc_dge", "sc_celltype", "sc_geneset", "sc_communication", "sc_regulon"])
        if "counts" in adata.layers:
            steps.append("sc_pseudobulk")
        steps.append("sc_composition")
    return steps


@click.command()
@click.option("--input", "input_path", required=True, help="Path to .h5ad, 10x dir/.h5, .loom, or .csv/.tsv.")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad path to save standardized object.")
@click.option("--min_cells", type=int, default=0, show_default=True, help="Drop genes detected in fewer than N cells.")
@click.option("--min_genes", type=int, default=0, show_default=True, help="Drop cells expressing fewer than N genes.")
@click.option(
    "--var_names",
    type=click.Choice(["gene_symbols", "gene_ids"]),
    default="gene_symbols",
    show_default=True,
    help="Feature column to use as var_names when loading 10x MTX.",
)
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    min_cells: int,
    min_genes: int,
    var_names: str,
) -> None:
    """Inspect a single-cell dataset and optionally save a standardized .h5ad."""
    info(f"Loading {input_path}")
    adata = load_adata(input_path, var_names=var_names, min_cells=min_cells, min_genes=min_genes)

    x_sem = infer_value_semantics(adata.X)
    has_counts = "counts" in adata.layers
    has_lognorm = "lognorm" in adata.layers
    mt_human = int(adata.var_names.str.contains(r"^MT-", regex=True).sum())
    mt_mouse = int(adata.var_names.str.contains(r"^mt-", regex=True).sum())
    inferred_species = "human" if mt_human >= mt_mouse and mt_human > 0 else ("mouse" if mt_mouse > 0 else "unknown")

    saved = save_adata(adata, output_path) if output_path else None

    result = {
        "input": input_path,
        "output": saved,
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "x_semantics": x_sem,
        "has_counts_layer": has_counts,
        "has_lognorm_layer": has_lognorm,
        "has_raw": adata.raw is not None,
        "layers": sorted(str(k) for k in adata.layers.keys()),
        "obsm": sorted(str(k) for k in adata.obsm.keys()),
        "uns_keys": sorted(str(k) for k in adata.uns.keys()),
        "obs_columns": _summarize_obs_columns(adata),
        "var_columns": [str(c) for c in adata.var.columns],
        "mt_genes_detected": {"human_MT": mt_human, "mouse_mt": mt_mouse, "inferred_species": inferred_species},
        "ready_steps": _ready_steps(adata),
    }
    emit(result, tool="sc_inspect", input_path=input_path)


if __name__ == "__main__":
    main()
