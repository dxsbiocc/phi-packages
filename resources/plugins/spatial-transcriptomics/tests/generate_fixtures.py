#!/usr/bin/env python3
"""Generate realistic sample fixtures for spatial-transcriptomics plugin tests."""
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
    write_tsv("lr_interactions.tsv", ["ligand","receptor","pathway"], [["IFNG","IFNGR1","IFN"],["CXCL12","CXCR4","CXCL"]])

if __name__ == "__main__":
    main()
