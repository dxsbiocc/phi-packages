#!/usr/bin/env python3
"""Generate realistic sample fixtures for single-cell-atac plugin tests."""
from __future__ import annotations
from pathlib import Path

FX = Path(__file__).resolve().parent / "fixtures"

def write_tsv(rel: str, header: list[str], rows: list[list[object]]) -> None:
    p = FX / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

def main() -> None:
    FX.mkdir(parents=True, exist_ok=True)
    write_tsv("peak2gene.tsv", ["peak","gene","r","fdr"],
              [[f"chr1:{10000+i*2000}-{10500+i*2000}", f"TG{i}", 0.65, 0.001] for i in range(1, 9)])
    write_tsv("motif_matches.tsv", ["peak","tf","score"],
              [[f"chr1:{10000+i*2000}-{10500+i*2000}", "STAT1", 12.5] for i in range(1, 9)])
    write_tsv("gene_tss.tsv", ["gene","chrom","tss"],
              [[f"TG{i}", "chr1", 10200 + i * 2000] for i in range(1, 9)])
    write_tsv("marker_peaks.tsv", ["region","group","log2fc","fdr"],
              [[f"chr1:{10000+i*2000}-{10500+i*2000}", "C0", 2.1, 0.001] for i in range(1, 9)])
    (FX / "chrom_sizes.tsv").write_text("chr1\t200000\n", encoding="utf-8")
    (FX / "ref_chr1.fa").write_text(">chr1\n" + ("ACGTTTCCGGGAAACTGATG" * 2000) + "\n", encoding="utf-8")

if __name__ == "__main__":
    main()
