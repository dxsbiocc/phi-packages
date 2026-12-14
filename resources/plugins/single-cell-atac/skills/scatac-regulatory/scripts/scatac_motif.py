#!/usr/bin/env python3
"""scatac_motif: TF motif enrichment on cluster-specific differentially accessible peaks."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, info, redirect_to_stderr


@click.command()
@click.option("--markers", "markers_path", required=True, help="TSV of cluster marker regions (columns: group, region).")
@click.option("--fasta", "fasta_path", required=True, help="Reference genome FASTA (.fa/.fasta) for sequence extraction.")
@click.option("--motifs", "motifs_path", default=None, help="Optional JASPAR/MEME motif file (uses SnapATAC2 cis_bp preset if omitted).")
@click.option("--output_dir", required=True, help="Output directory for motif enrichment results.")
@click.option("--max_fdr", type=float, default=0.05, show_default=True, help="Adjusted p-value cutoff for enriched motifs.")
@handle_errors
def main(
    markers_path: str,
    fasta_path: str,
    motifs_path: str | None,
    output_dir: str,
    max_fdr: float,
) -> None:
    """Run TF motif enrichment on cluster-specific accessible peak sets via SnapATAC2."""
    import snapatac2 as snap

    mp = Path(markers_path)
    fp = Path(fasta_path)
    if not mp.is_file():
        raise FileNotFoundError(f"Markers TSV not found: {mp}")
    if not fp.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {fp}")

    df = pd.read_csv(mp, sep="\t")
    if "group" not in df.columns or "region" not in df.columns:
        raise ValueError("Markers TSV must contain 'group' and 'region' columns (from scatac_markers.py).")

    regions_by_group = {
        str(g): sub["region"].astype(str).tolist()
        for g, sub in df.groupby("group")
        if len(sub) > 0
    }
    if not regions_by_group:
        raise ValueError("No regions found in markers TSV.")

    motifs = snap.read_motifs(motifs_path) if (motifs_path and Path(motifs_path).is_file()) else snap.datasets.cis_bp(unique=True)
    info(f"Running motif enrichment across {len(regions_by_group)} groups")
    with redirect_to_stderr():
        enr = snap.tl.motif_enrichment(
            motifs=motifs,
            regions=regions_by_group,
            genome_fasta=str(fp),
        )

    frames = []
    for grp, tbl in enr.items():
        pdf = tbl.to_pandas() if hasattr(tbl, "to_pandas") else pd.DataFrame(tbl)
        pdf.insert(0, "group", str(grp))
        frames.append(pdf)
    all_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    sig_df = all_df[all_df["adjusted p-value"] <= max_fdr].copy() if ("adjusted p-value" in all_df.columns) else all_df

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = out_dir / "scatac_motif_enrichment.tsv"
    all_df.to_csv(out_tsv, sep="\t", index=False, encoding="utf-8")

    result = {
        "markers": markers_path,
        "fasta": fasta_path,
        "n_groups": len(regions_by_group),
        "n_tests": int(len(all_df)),
        "n_significant": int(len(sig_df)),
        "top_motifs": sig_df.head(20).to_dict(orient="records") if not sig_df.empty else [],
        "tables": [str(out_tsv)],
    }
    emit(result, tool="scatac_motif", input_path=markers_path)


if __name__ == "__main__":
    main()
