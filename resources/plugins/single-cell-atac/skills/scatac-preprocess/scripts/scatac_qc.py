#!/usr/bin/env python3
"""scatac_qc: scATAC QC (n_fragment, TSSe, frac_dup, frac_mito), Scrublet doublets, and filtering."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import configure_matplotlib, emit, handle_errors, info, obs_to_pandas, open_snap, redirect_to_stderr, save_fig


def _plot_qc(obs: pd.DataFrame, out_path: Path, title: str) -> str:
    import matplotlib.pyplot as plt

    cols = [c for c in ("n_fragment", "tsse", "frac_dup", "frac_mito") if c in obs.columns]
    if not cols:
        cols = [c for c in obs.columns if np.issubdtype(obs[c].dtype, np.number)][:3]
    fig, axes = plt.subplots(1, max(1, len(cols)), figsize=(4.0 * max(1, len(cols)), 3.8))
    if len(cols) <= 1:
        axes = [axes]
    for ax, col in zip(axes, cols):
        vals = obs[col].dropna().to_numpy(dtype=np.float64)
        ax.hist(vals, bins=40, color="#2B6CB0", alpha=0.85, edgecolor="white", linewidth=0.4)
        ax.set_title(f"{title}: {col}")
        ax.set_xlabel(col)
        ax.set_ylabel("Cells")
    fig.tight_layout()
    return save_fig(fig, out_path)


@click.command()
@click.option("--input", "input_path", required=True, help="Input SnapATAC2 .h5ad path.")
@click.option("--output", "output_path", required=True, help="Output QC-filtered .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for QC plots and cell metrics TSV.")
@click.option("--gtf", default=None, help="Optional GTF/GFF3 annotation path for TSSe calculation (uses genome preset if omitted).")
@click.option("--genome", default="hg38", show_default=True, help="Genome preset (hg38, mm10, hg19, mm39) for TSSe if --gtf omitted.")
@click.option("--min_counts", type=int, default=1000, show_default=True, help="Minimum unique fragments per cell.")
@click.option("--max_counts", type=int, default=100000, show_default=True, help="Maximum unique fragments per cell.")
@click.option("--min_tsse", type=float, default=5.0, show_default=True, help="Minimum TSS enrichment score.")
@click.option("--max_mito", type=float, default=0.1, show_default=True, help="Maximum mitochondrial fragment fraction (0-1).")
@click.option("--detect_doublets", is_flag=True, default=False, help="Run SnapATAC2 Scrublet doublet detection and remove doublets.")
@handle_errors
def main(
    input_path: str,
    output_path: str,
    output_dir: str | None,
    gtf: str | None,
    genome: str,
    min_counts: int,
    max_counts: int,
    min_tsse: float,
    max_mito: float,
    detect_doublets: bool,
) -> None:
    """Compute scATAC QC metrics (TSSe, fragments, mito), detect doublets, and filter cells."""
    import snapatac2 as snap

    if min_counts < 0 or max_counts < min_counts:
        raise ValueError(f"Invalid fragment count range: [{min_counts}, {max_counts}].")
    if min_tsse < 0 or not (0.0 <= max_mito <= 1.0):
        raise ValueError("min_tsse must be >= 0 and max_mito must be in [0, 1].")

    configure_matplotlib()
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    if in_p.resolve() != out_p.resolve():
        shutil.copy2(in_p, out_p)

    out_dir = Path(output_dir) if output_dir else out_p.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []
    warnings: list[str] = []

    with open_snap(out_p, backed="r+") as adata:
        cells_before = int(adata.n_obs)
        if cells_before == 0:
            raise ValueError("Input scATAC AnnData has 0 cells.")

        # Compute TSSe if fragments exist and tsse is missing
        has_frags = "fragment_paired" in adata.obsm or "fragment_single" in adata.obsm
        if has_frags and "tsse" not in list(obs_to_pandas(adata).columns):
            gene_anno = gtf if (gtf and Path(gtf).is_file()) else getattr(snap.genome, genome, None)
            if gene_anno is not None:
                info("Computing TSS enrichment (TSSe)")
                with redirect_to_stderr():
                    snap.metrics.tsse(adata, gene_anno)
            else:
                warnings.append("TSSe skipped: no --gtf provided and genome preset unavailable.")

        obs_before = obs_to_pandas(adata)
        figures.append(_plot_qc(obs_before, out_dir / "scatac_qc_before.png", "Before QC"))

        removed_by: dict[str, int] = {}
        keep = np.ones(cells_before, dtype=bool)
        if "n_fragment" in obs_before.columns:
            arr = pd.to_numeric(obs_before["n_fragment"], errors="coerce").to_numpy(dtype=np.float64)
            if np.any(np.isfinite(arr)):
                m_na = ~np.isfinite(arr)
                m_low = (~m_na) & (arr < min_counts)
                m_hi = (~m_na) & (arr > max_counts)
                if int(m_na.sum()) > 0:
                    removed_by["n_fragment_missing"] = int(m_na.sum())
                removed_by[f"n_fragment<{min_counts}"] = int(m_low.sum())
                removed_by[f"n_fragment>{max_counts}"] = int(m_hi.sum())
                keep &= ~(m_na | m_low | m_hi)
            else:
                warnings.append("n_fragment column contains only non-finite values; skipped fragment count filter.")
        if "tsse" in obs_before.columns:
            tsse_arr = pd.to_numeric(obs_before["tsse"], errors="coerce").to_numpy(dtype=np.float64)
            if np.any(np.isfinite(tsse_arr)):
                m_tsse = (~np.isfinite(tsse_arr)) | (tsse_arr < min_tsse)
                removed_by[f"tsse<{min_tsse}"] = int(m_tsse.sum())
                keep &= ~m_tsse
            else:
                warnings.append("tsse column contains only non-finite values; skipped TSSe filter.")
        if "frac_mito" in obs_before.columns:
            mt_arr = pd.to_numeric(obs_before["frac_mito"], errors="coerce").to_numpy(dtype=np.float64)
            if np.any(np.isfinite(mt_arr)):
                m_mt = (~np.isfinite(mt_arr)) | (mt_arr > max_mito)
                removed_by[f"frac_mito>{max_mito}"] = int(m_mt.sum())
                keep &= ~m_mt
            else:
                warnings.append("frac_mito column contains only non-finite values; skipped mitochondrial filter.")

        if int(keep.sum()) == 0:
            raise ValueError("All cells were filtered out; relax min_counts/min_tsse/max_mito.")

        with redirect_to_stderr():
            adata.subset(obs_indices=np.flatnonzero(keep), inplace=True)
            if detect_doublets and adata.n_obs >= 40:
                info("Running SnapATAC2 Scrublet doublet detection")
                if adata.n_vars == 0 and has_frags:
                    snap.pp.add_tile_matrix(adata, bin_size=500)
                snap.pp.select_features(adata, n_features=min(50000, max(1000, adata.n_vars)))
                snap.pp.scrublet(adata)
                snap.pp.filter_doublets(adata)
                removed_by["scrublet_doublets"] = int(int(keep.sum()) - adata.n_obs)

        cells_after = int(adata.n_obs)
        obs_after = obs_to_pandas(adata)
        figures.append(_plot_qc(obs_after, out_dir / "scatac_qc_after.png", "After QC"))
        tbl_path = out_dir / "scatac_qc_metrics.tsv"
        obs_after.to_csv(tbl_path, sep="\t", encoding="utf-8")
        tables.append(str(tbl_path))

    kept_frac = float(cells_after / max(1, cells_before))
    if kept_frac < 0.5:
        warnings.append(f"Only {kept_frac:.1%} of cells survived QC ({cells_after}/{cells_before}).")

    result = {
        "input": input_path,
        "output": str(out_p),
        "cells_before": cells_before,
        "cells_after": cells_after,
        "kept_fraction": round(kept_frac, 4),
        "removed_by_criterion": removed_by,
        "warnings": warnings,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="scatac_qc", input_path=input_path)


if __name__ == "__main__":
    main()
