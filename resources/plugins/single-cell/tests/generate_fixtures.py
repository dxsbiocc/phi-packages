#!/usr/bin/env python3
"""Generate realistic sample fixtures for single-cell plugin tests."""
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
    go_rows = [[f"CHR7_G{i:02d}", "chr7", i*100000, i*100000+25000] for i in range(1, 16)] + \
              [[f"CHR10_G{i:02d}", "chr10", i*100000, i*100000+25000] for i in range(1, 16)]
    write_tsv("gene_order.tsv", ["gene","chromosome","start","end"], go_rows)
    (FX / "genesets.gmt").write_text("HALLMARK_INTERFERON\tNA\tSTAT1\tISG15\tIFIT1\tMX1\tCD3D\nHALLMARK_GLYCOLYSIS\tNA\tHK2\tLDHA\tPKM\tGAPDH\tCD14\n", encoding="utf-8")
    write_tsv("regulon_network.tsv", ["source","target","weight"],
              [["STAT1","ISG15",1.0],["STAT1","IFIT1",0.9],["STAT1","MX1",0.85],["STAT1","CD3D",0.7],["STAT1","NKG7",0.65]])
    write_tsv("lr_interactions.tsv", ["ligand","receptor","pathway"], [["IFNG","IFNGR1","IFN"],["TNF","TNFRSF1A","TNF"]])

if __name__ == "__main__":
    main()
