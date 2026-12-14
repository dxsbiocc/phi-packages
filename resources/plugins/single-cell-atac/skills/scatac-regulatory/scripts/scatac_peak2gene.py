#!/usr/bin/env python3
"""scatac_peak2gene: Cis peak-to-gene correlation linkage within a genomic distance window."""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import bh_fdr, emit, handle_errors, info, load_in_memory_adata

PEAK_RE = re.compile(r"^([^:\-]+)[:\-](\d+)-(\d+)$")


def _parse_peak(name: str) -> tuple[str, int] | None:
    m = PEAK_RE.match(name.strip())
    if not m:
        return None
    return m.group(1), (int(m.group(2)) + int(m.group(3))) // 2


@click.command()
@click.option("--peak_matrix", required=True, help="Cell-by-peak .h5ad path.")
@click.option("--gene_matrix", required=True, help="Matched-barcode gene activity or paired scRNA .h5ad path.")
@click.option("--gene_tss", required=True, help="TSV/CSV of gene TSS coordinates (columns: gene, chrom, tss).")
@click.option("--output_dir", required=True, help="Output directory for peak2gene_links.tsv.")
@click.option("--window_bp", type=int, default=250000, show_default=True, help="Maximum cis distance (bp) from TSS.")
@click.option("--min_corr", type=float, default=0.2, show_default=True, help="Minimum positive Pearson correlation.")
@click.option("--max_fdr", type=float, default=0.05, show_default=True, help="Maximum BH FDR cutoff.")
@handle_errors
def main(
    peak_matrix: str,
    gene_matrix: str,
    gene_tss: str,
    output_dir: str,
    window_bp: int,
    min_corr: float,
    max_fdr: float,
) -> None:
    """Link cis accessible peaks to nearby genes via barcode-matched correlation."""
    info("Loading peak and gene matrices")
    pk_ad = load_in_memory_adata(peak_matrix)
    gn_ad = load_in_memory_adata(gene_matrix)

    shared_cells = pk_ad.obs_names.intersection(gn_ad.obs_names)
    if len(shared_cells) < 10:
        raise ValueError(f"Only {len(shared_cells)} shared barcodes between peak_matrix and gene_matrix (<10).")
    pk_ad = pk_ad[shared_cells, :].copy()
    gn_ad = gn_ad[shared_cells, :].copy()

    tp = Path(gene_tss)
    if not tp.is_file():
        raise FileNotFoundError(f"gene_tss table not found: {tp}")
    sep = "," if tp.suffix.lower() == ".csv" else "\t"
    tss_df = pd.read_csv(tp, sep=sep)
    cols = {c.strip().lower(): c for c in tss_df.columns}
    for req in ("gene", "chrom", "tss"):
        if req not in cols:
            raise ValueError(f"gene_tss table requires columns: gene, chrom, tss (got {list(tss_df.columns)}).")

    # Index peaks by chromosome
    chrom_peaks: dict[str, list[tuple[int, int, str]]] = {}
    for j, pname in enumerate(pk_ad.var_names):
        parsed = _parse_peak(str(pname))
        if parsed:
            chrom, mid = parsed
            chrom_peaks.setdefault(chrom, []).append((mid, j, str(pname)))

    X_pk = pk_ad.X.toarray().astype(np.float64) if hasattr(pk_ad.X, "toarray") else np.asarray(pk_ad.X, dtype=np.float64)
    gn_src = gn_ad.layers["lognorm"] if "lognorm" in gn_ad.layers else (gn_ad.raw.X if (gn_ad.raw is not None and gn_ad.raw.n_vars == gn_ad.n_vars) else gn_ad.X)
    X_gn = gn_src.toarray().astype(np.float64) if hasattr(gn_src, "toarray") else np.asarray(gn_src, dtype=np.float64)
    gn_map = {str(g): i for i, g in enumerate(gn_ad.var_names)}

    rows = []
    for _, r in tss_df.iterrows():
        gene = str(r[cols["gene"]]).strip()
        chrom = str(r[cols["chrom"]]).strip()
        tss = int(r[cols["tss"]])
        if gene not in gn_map or chrom not in chrom_peaks:
            continue
        g_vec = X_gn[:, gn_map[gene]]
        if np.std(g_vec) < 1e-12:
            continue
        for mid, p_idx, pname in chrom_peaks[chrom]:
            dist = abs(mid - tss)
            if dist > window_bp:
                continue
            p_vec = X_pk[:, p_idx]
            if np.std(p_vec) < 1e-12:
                continue
            corr, pval = pearsonr(p_vec, g_vec)
            if np.isfinite(corr):
                rows.append({"gene": gene, "peak": pname, "distance_bp": dist, "pearson_r": round(float(corr), 4), "pvalue": float(pval)})

    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        out_df["padj"] = bh_fdr(out_df["pvalue"].to_numpy())
        out_df = out_df.sort_values(["padj", "pearson_r"], ascending=[True, False]).reset_index(drop=True)
        sig_df = out_df[(out_df["padj"] <= max_fdr) & (out_df["pearson_r"] >= min_corr)].copy()
    else:
        sig_df = out_df

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_path = out_dir / "scatac_peak2gene_links.tsv"
    out_df.to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")

    result = {
        "peak_matrix": peak_matrix,
        "gene_matrix": gene_matrix,
        "n_shared_cells": int(len(shared_cells)),
        "window_bp": window_bp,
        "n_links_tested": int(len(out_df)),
        "n_significant_links": int(len(sig_df)),
        "top_links": sig_df.head(20).to_dict(orient="records") if not sig_df.empty else [],
        "tables": [str(tbl_path)],
    }
    emit(result, tool="scatac_peak2gene", input_path=peak_matrix)


if __name__ == "__main__":
    main()
