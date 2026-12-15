#!/usr/bin/env python3
"""Generate realistic sample fixtures for drug-discovery plugin tests."""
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
    compounds = [
        ("CMP01", "O=C(Nc1ccccc1)c1ccccc1", 6.2, -7.8, -6.5, 1),
        ("CMP02", "O=C(Nc1ccc(F)cc1)c1ccccc1", 7.4, -8.9, -7.2, 1),
        ("CMP03", "O=C(Nc1ccc(Cl)cc1)c1ccccc1", 7.8, -9.2, -7.5, 1),
        ("CMP04", "O=C(Nc1ccc(C)cc1)c1ccccc1", 5.9, -7.1, -6.0, 0),
        ("CMP05", "O=C(Nc1ccc(OC)cc1)c1ccccc1", 6.5, -7.9, -6.4, 0),
        ("CMP06", "O=C(Nc1ccc(F)cc1)c1ccc(C)cc1", 8.3, -9.6, -8.0, 1),
        ("CMP07", "O=C(Nc1ccc(Cl)cc1)c1ccc(C)cc1", 8.6, -9.8, -8.3, 1),
        ("CMP08", "O=C(Nc1ccccc1)c1ccc(OC)cc1", 5.5, -6.8, -5.8, 0),
        ("CMP09", "O=C(Nc1ccc(F)cc1)c1ccc(OC)cc1", 7.1, -8.4, -7.0, 1),
        ("CMP10", "O=C(Nc1ccc(N(=O)=O)cc1)c1ccccc1", 5.1, -6.2, -5.2, 0),
        ("CMP11", "CC(=O)Oc1ccccc1C(=O)O", 4.8, -5.9, -5.0, 0),
        ("CMP12", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", 4.5, -5.5, -4.8, 0),
    ]
    write_tsv("compounds.tsv", ["compound_id","smiles","pIC50","docking_score","mmgbsa_score","is_active"], [list(c) for c in compounds])
    write_tsv("docking_scores.tsv", ["compound_id","docking_score","mmgbsa_score","is_active"], [[c[0], c[3], c[4], c[5]] for c in compounds])

if __name__ == "__main__":
    main()
