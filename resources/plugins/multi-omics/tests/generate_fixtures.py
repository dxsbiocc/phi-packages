#!/usr/bin/env python3
"""Generate realistic sample fixtures for multi-omics plugin tests."""
from __future__ import annotations
import random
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
    rng = random.Random(42)
    samples = [f"S{i:02d}" for i in range(1, 17)]
    write_tsv("metadata.tsv", ["sample_id","group","outcome","os_months","event"],
              [[s, "Case" if i < 8 else "Control", "Case" if i < 8 else "Control", round(rng.uniform(6,48),1), 1 if i < 8 else 0] for i, s in enumerate(samples)])
    genes = [f"G{i:02d}" for i in range(1, 21)]
    rna_rows, prot_rows = [], []
    for gi, g in enumerate(genes):
        sh = 1.8 if gi < 6 else 0.0
        rna_rows.append([g] + [round(8.0 + (sh if i < 8 else 0.0) + rng.gauss(0, 0.4), 3) for i in range(16)])
        prot_rows.append([g] + [round(20.0 + (sh*0.9 if gi < 4 else 0.0) + rng.gauss(0, 0.4), 3) for i in range(16)])
    write_tsv("rna_matrix.tsv", ["feature"] + samples, rna_rows)
    write_tsv("prot_matrix.tsv", ["feature"] + samples, prot_rows)
    write_tsv("rna_de.tsv", ["gene","log2FoldChange","padj","stat"], [[g, 1.8 if i<6 else 0.1, 0.001 if i<6 else 0.6, 5.0 if i<6 else 0.3] for i, g in enumerate(genes)])
    write_tsv("prot_de.tsv", ["gene","log2FoldChange","padj","stat"], [[g, 1.5 if i<4 else 0.05, 0.002 if i<4 else 0.7, 4.5 if i<4 else 0.2] for i, g in enumerate(genes)])
    (FX / "pathways.gmt").write_text("MO_PW1\tNA\tG01\tG02\tG03\tG04\tG05\nMO_PW2\tNA\tG11\tG12\tG13\tG14\tG15\n", encoding="utf-8")

if __name__ == "__main__":
    main()
