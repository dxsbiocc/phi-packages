#!/usr/bin/env python3
"""st_qc: Spatial transcriptomics QC metrics, tissue-level spatial QC maps, and spot/cell filtering."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    configure_matplotlib,
    emit,
    handle_errors,
    infer_value_semantics,
    info,
    load_spatial_adata,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input spatial .h5ad or platform directory.")
@click.option("--output", "output_path", default=None, help="Output QC-filtered .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for spatial QC maps and metrics TSV.")
@click.option("--min_counts", type=int, default=100, show_default=True, help="Minimum UMI counts per spot/cell.")
@click.option("--max_counts", type=int, default=None, help="Optional maximum UMI counts per spot/cell.")
@click.option("--min_genes", type=int, default=50, show_default=True, help="Minimum detected genes per spot/cell.")
@click.option("--mt_max", type=float, default=25.0, show_default=True, help="Maximum mitochondrial percentage (0-100).")
@click.option("--min_cells", type=int, default=3, show_default=True, help="Minimum spots/cells expressing a gene.")
@click.option("--mt_pattern", default="^MT-", show_default=True, help="Mitochondrial gene regex (^MT- human, ^mt- mouse).")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    min_counts: int,
    max_counts: int | None,
    min_genes: int,
    mt_max: float,
    min_cells: int,
    mt_pattern: str,
) -> None:
    """Compute spatial QC metrics, filter spots/cells and genes, and plot spatial QC maps."""
    import scanpy as sc

    if min_counts < 0 or min_genes < 0 or min_cells < 0:
        raise ValueError("min_counts, min_genes, and min_cells must be >= 0.")
    if max_counts is not None and max_counts < min_counts:
        raise ValueError(f"max_counts ({max_counts}) must be >= min_counts ({min_counts}).")
    if not (0.0 <= mt_max <= 100.0):
        raise ValueError(f"mt_max ({mt_max}) must be in [0, 100].")

    configure_matplotlib()
    adata, platform = load_spatial_adata(input_path)
    warnings: list[str] = []
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    else:
        sem = infer_value_semantics(adata.X)
        if sem == "scaled_or_centered":
            raise ValueError("st_qc requires raw counts, but X is scaled/negative and has no layers['counts'].")
        if sem == "log_normalized":
            warnings.append("Input appears log-normalized without layers['counts']; QC cutoffs expect raw counts.")

    obs_before = int(adata.n_obs)
    genes_before = int(adata.n_vars)
    adata.var["mt"] = adata.var_names.str.contains(mt_pattern, regex=True)
    qc_vars = ["mt"] if bool(adata.var["mt"].any()) else []
    pct_top = tuple(p for p in (20, 50, 100) if p < adata.n_vars) or None
    with redirect_to_stderr():
        sc.pp.calculate_qc_metrics(adata, qc_vars=qc_vars, percent_top=pct_top, log1p=False, inplace=True)
    if "pct_counts_mt" not in adata.obs.columns:
        adata.obs["pct_counts_mt"] = 0.0

    keep = np.ones(obs_before, dtype=bool)
    removed_by: dict[str, int] = {}
    for label, mask in (
        (f"min_counts<{min_counts}", adata.obs["total_counts"].to_numpy() < min_counts),
        (f"min_genes<{min_genes}", adata.obs["n_genes_by_counts"].to_numpy() < min_genes),
        (f"mt_max>{mt_max}", adata.obs["pct_counts_mt"].to_numpy() > mt_max),
    ):
        removed_by[label] = int(mask.sum())
        keep &= ~mask
    if max_counts is not None:
        m_hi = adata.obs["total_counts"].to_numpy() > max_counts
        removed_by[f"max_counts>{max_counts}"] = int(m_hi.sum())
        keep &= ~m_hi

    if int(keep.sum()) == 0:
        raise ValueError("All spots/cells were filtered out; relax QC thresholds.")

    adata = adata[keep, :].copy()
    if min_cells > 0:
        with redirect_to_stderr():
            sc.pp.filter_genes(adata, min_cells=min_cells)
    adata.layers["counts"] = adata.X.copy()

    figures: list[str] = []
    tables: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        if "spatial" in adata.obsm:
            figures.append(plot_spatial_scatter(adata, "total_counts", out_dir / "spatial_qc_counts.png", "Spatial Total Counts (After QC)"))
            figures.append(plot_spatial_scatter(adata, "pct_counts_mt", out_dir / "spatial_qc_mt.png", "Spatial % MT (After QC)"))
        tbl_path = out_dir / "spatial_qc_metrics.tsv"
        adata.obs[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].to_csv(tbl_path, sep="\t", encoding="utf-8")
        tables.append(str(tbl_path))

    saved = save_adata(adata, output_path) if output_path else None
    kept_frac = float(adata.n_obs / max(1, obs_before))
    if kept_frac < 0.5:
        warnings.append(f"Only {kept_frac:.1%} of spots/cells survived QC ({adata.n_obs}/{obs_before}).")

    result = {
        "input": input_path,
        "output": saved,
        "platform": platform,
        "obs_before": obs_before,
        "obs_after": int(adata.n_obs),
        "kept_fraction": round(kept_frac, 4),
        "genes_before": genes_before,
        "genes_after": int(adata.n_vars),
        "removed_by_criterion": removed_by,
        "warnings": warnings,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="st_qc", input_path=input_path)


if __name__ == "__main__":
    main()
