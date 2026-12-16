#!/usr/bin/env python3
"""scatac_peaks: Per-cluster MACS3 peak calling, peak merging, and cell-by-peak matrix export."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import click
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, info, obs_to_pandas, open_snap, redirect_to_stderr, resolve_chrom_sizes


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered SnapATAC2 .h5ad with fragments.")
@click.option("--output", "output_path", required=True, help="Output .h5ad path storing peak annotations.")
@click.option("--peak_matrix", default=None, help="Optional output .h5ad path for the cell-by-peak count matrix.")
@click.option("--output_dir", required=True, help="Directory for merged peaks BED/TSV table.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster/cell-type column for per-group MACS3 peak calling.")
@click.option("--genome", default="hg38", show_default=True, help="Genome preset (hg38, mm10, hg19, mm39).")
@click.option("--chrom_sizes", default=None, help="Optional 2-column chromosome sizes file.")
@click.option("--qvalue", type=float, default=0.05, show_default=True, help="MACS3 q-value cutoff.")
@click.option("--half_width", type=int, default=250, show_default=True, help="Fixed half-width (bp) around peak summits when merging.")
@handle_errors
def main(
    input_path: str,
    output_path: str,
    peak_matrix: str | None,
    output_dir: str,
    group_by: str,
    genome: str,
    chrom_sizes: str | None,
    qvalue: float,
    half_width: int,
) -> None:
    """Call per-cluster MACS3 peaks, merge consensus peaks, and build a cell-by-peak matrix."""
    import snapatac2 as snap

    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    if in_p.resolve() != out_p.resolve():
        shutil.copy2(in_p, out_p)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sizes = resolve_chrom_sizes(genome, chrom_sizes)

    with open_snap(out_p, backed="r+") as adata:
        if group_by not in list(obs_to_pandas(adata).columns):
            raise ValueError(f"group_by '{group_by}' not in adata.obs.")
        if "fragment_paired" not in adata.obsm and "fragment_single" not in adata.obsm:
            raise ValueError("MACS3 peak calling requires fragment data in adata.obsm; import fragments.tsv.gz first.")

        info(f"Calling MACS3 peaks by '{group_by}' (qvalue={qvalue})")
        with redirect_to_stderr():
            snap.tl.macs3(adata, groupby=group_by, qvalue=qvalue)
            peaks_df = snap.tl.merge_peaks(adata.uns["macs3"], chrom_sizes=sizes, half_width=half_width)
            if hasattr(peaks_df, "to_pandas"):
                peaks_pd = peaks_df.to_pandas()
            else:
                peaks_pd = pd.DataFrame(peaks_df)

            peaks_tsv = out_dir / "consensus_peaks.tsv"
            peaks_pd.to_csv(peaks_tsv, sep="\t", index=False, encoding="utf-8")

            peak_mat_saved = None
            if peak_matrix:
                pm_p = Path(peak_matrix)
                pm_p.parent.mkdir(parents=True, exist_ok=True)
                pmat = snap.pp.make_peak_matrix(adata, use_rep=peaks_df["Peaks"], file=str(pm_p))
                try:
                    n_peaks_mat = int(pmat.n_vars)
                finally:
                    pmat.close()
                peak_mat_saved = str(pm_p)
            else:
                n_peaks_mat = int(len(peaks_pd))

    result = {
        "input": input_path,
        "output": str(out_p),
        "peak_matrix": peak_mat_saved,
        "group_by": group_by,
        "qvalue": float(qvalue),
        "n_consensus_peaks": int(len(peaks_pd)),
        "n_peak_matrix_features": n_peaks_mat,
        "tables": [str(peaks_tsv)],
    }
    emit(result, tool="scatac_peaks", input_path=input_path)


if __name__ == "__main__":
    main()
