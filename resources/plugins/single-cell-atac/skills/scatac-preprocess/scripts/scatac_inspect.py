#!/usr/bin/env python3
"""scatac_inspect: Inspect scATAC fragments.tsv.gz, BAM, .h5ad, or peak/tile matrices."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, info, load_in_memory_adata, obs_to_pandas, open_snap, redirect_to_stderr, resolve_chrom_sizes


def _detect_input_kind(path: Path) -> str:
    low = path.name.lower()
    if low.endswith(".h5ad"):
        return "h5ad"
    if low.endswith(".bam"):
        return "bam"
    if "fragment" in low or low.endswith((".tsv.gz", ".bed.gz", ".fragments.gz")):
        return "fragments"
    if path.is_dir() or low.endswith((".h5", ".csv", ".csv.gz", ".tsv")):
        return "peak_matrix"
    return "unknown"


@click.command()
@click.option("--input", "input_path", required=True, help="10x fragments.tsv.gz, BAM, .h5ad, or peak/tile matrix.")
@click.option("--output", "output_path", default=None, help="Optional .h5ad path to import fragments or save standardized AnnData.")
@click.option("--genome", default="hg38", show_default=True, help="Genome build (hg38, mm10, hg19, mm39).")
@click.option("--chrom_sizes", default=None, help="Optional 2-column chromosome sizes file.")
@click.option("--min_num_fragments", type=int, default=200, show_default=True, help="Minimum fragments per barcode when importing fragments.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    genome: str,
    chrom_sizes: str | None,
    min_num_fragments: int,
) -> None:
    """Inspect a scATAC input and optionally import fragments into a SnapATAC2 .h5ad."""
    p = Path(input_path)
    if not p.exists():
        raise FileNotFoundError(f"Input path not found: {p}")

    kind = _detect_input_kind(p)
    info(f"Inspecting {input_path} (detected kind: {kind})")
    saved = None
    n_cells = 0
    n_features = 0
    obs_cols: list[str] = []
    obsm_keys: list[str] = []
    uns_keys: list[str] = []
    has_fragments = False

    if kind == "fragments":
        import snapatac2 as snap

        sizes = resolve_chrom_sizes(genome, chrom_sizes)
        if output_path:
            out_p = Path(output_path)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            with redirect_to_stderr():
                adata = snap.pp.import_data(
                    str(p),
                    chrom_sizes=sizes,
                    file=str(out_p),
                    min_num_fragments=min_num_fragments,
                    sorted_by_barcode=False,
                )
                try:
                    n_cells = int(adata.n_obs)
                    n_features = int(adata.n_vars)
                    obs_cols = list(obs_to_pandas(adata).columns)
                    obsm_keys = list(adata.obsm.keys())
                    uns_keys = list(adata.uns.keys())
                    has_fragments = "fragment_paired" in adata.obsm or "fragment_single" in adata.obsm
                finally:
                    adata.close()
            saved = str(out_p)
        else:
            has_fragments = True
    elif kind == "h5ad":
        with open_snap(p, backed="r") as adata:
            n_cells = int(adata.n_obs)
            n_features = int(adata.n_vars)
            obs_cols = list(obs_to_pandas(adata).columns)
            obsm_keys = list(adata.obsm.keys())
            uns_keys = list(adata.uns.keys())
            has_fragments = "fragment_paired" in obsm_keys or "fragment_single" in obsm_keys
    elif kind == "peak_matrix":
        adata = load_in_memory_adata(p)
        n_cells = int(adata.n_obs)
        n_features = int(adata.n_vars)
        obs_cols = list(obs_to_pandas(adata).columns)
        obsm_keys = list(adata.obsm.keys())
        uns_keys = list(adata.uns.keys())
        if output_path:
            out_p = Path(output_path)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(str(out_p))
            saved = str(out_p)

    ready = ["scatac_qc"]
    if n_features > 0 or has_fragments:
        ready.append("scatac_preprocess")
    if "X_spectral" in obsm_keys or "X_pca" in obsm_keys:
        ready.extend(["scatac_integrate", "scatac_peaks", "scatac_markers", "scatac_annotate"])
    if n_features > 0:
        ready.extend(["scatac_motif", "scatac_tf_deviation", "scatac_peak2gene"])

    result = {
        "input": input_path,
        "input_kind": kind,
        "genome": genome,
        "output": saved,
        "n_cells": n_cells,
        "n_features": n_features,
        "has_fragments": has_fragments,
        "obs_columns": obs_cols,
        "obsm": obsm_keys,
        "uns_keys": uns_keys,
        "ready_steps": ready,
    }
    emit(result, tool="scatac_inspect", input_path=input_path)


if __name__ == "__main__":
    main()
