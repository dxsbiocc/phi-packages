#!/usr/bin/env python3
"""Generate realistic sample fixtures for proteomics plugin tests."""
from __future__ import annotations
import math, random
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
    samples = ["C1","C2","C3","T1","T2","T3"]
    write_tsv("metadata.tsv", ["sample_id","group","batch"],
              [["C1","Control","B1"],["C2","Control","B1"],["C3","Control","B2"],
               ["T1","Treated","B1"],["T2","Treated","B1"],["T3","Treated","B2"]])
    # Protein intensity matrix (log2)
    prots = ["EGFR","AKT1","MTOR","STAT1","MAPK1","TP53","CDK2","SRC","MYC","GAPDH","ACTB","TUBB"]
    p_rows = []
    for i, pr in enumerate(prots):
        shift = 2.0 if i < 4 else (-1.8 if i < 7 else 0.0)
        vals = [round(22.0 + rng.gauss(0, 0.25), 3) for _ in range(3)] + [round(22.0 + shift + rng.gauss(0, 0.25), 3) for _ in range(3)]
        p_rows.append([pr] + vals)
    write_tsv("protein_matrix.tsv", ["protein"] + samples, p_rows)
    # Peptide matrix for rollup
    pep_rows = [[f"{pr}_PEP{j}", pr] + [round(20.0 + rng.gauss(0, 0.3), 3) for _ in samples] for pr in prots[:6] for j in (1, 2, 3)]
    write_tsv("peptide_matrix.tsv", ["peptide","protein"] + samples, pep_rows)
    # PTM sites + shared-substrate kinase table
    sites = [f"SHARED_S{i}" for i in range(1,6)] + [f"K1_S{i}" for i in range(1,6)] + [f"K2_S{i}" for i in range(1,6)] + [f"BG_S{i}" for i in range(1,16)]
    ptm_rows = []
    for s in sites:
        sh = 2.5 if s.startswith("SHARED_") else (2.2 if s.startswith("K1_") else (-2.2 if s.startswith("K2_") else 0.0))
        ptm_rows.append([s] + [round(20.0+rng.gauss(0,0.2),3) for _ in range(3)] + [round(20.0+sh+rng.gauss(0,0.2),3) for _ in range(3)])
    write_tsv("ptm_sites.tsv", ["site_id"] + samples, ptm_rows)
    k_rows = [["KIN_A", f"SHARED_S{i}"] for i in range(1,6)] + [["KIN_A", f"K1_S{i}"] for i in range(1,6)] + \
             [["KIN_B", f"SHARED_S{i}"] for i in range(1,6)] + [["KIN_B", f"K2_S{i}"] for i in range(1,6)]
    write_tsv("kinase_substrates.tsv", ["kinase","substrate"], k_rows)
    # DE table & GMT
    write_tsv("de_results.tsv", ["protein","logFC","P.Value","adj.P.Val","t"],
              [[pr, 2.1 if i<4 else (-1.9 if i<7 else 0.1), 1e-4 if i<7 else 0.6, 5e-4 if i<7 else 0.7, 6.0 if i<4 else (-5.5 if i<7 else 0.3)] for i, pr in enumerate(prots)])
    (FX / "pathways.gmt").write_text("PI3K_AKT_MTOR\tNA\tEGFR\tAKT1\tMTOR\tMAPK1\tSRC\nCELL_CYCLE\tNA\tTP53\tCDK2\tMYC\tTUBB\tACTB\n", encoding="utf-8")
    # TPP thermal stability matrix (melt curves across 6 temperatures)
    tpp_samples = [f"{g}_T{t}" for g in ("Control","Treated") for t in (40,46,52,58,64,70)]
    write_tsv("tpp_metadata.tsv", ["sample_id","group","temperature"],
              [[f"{g}_T{t}", g, t] for g in ("Control","Treated") for t in (40,46,52,58,64,70)])
    tpp_rows = []
    for i, pr in enumerate(prots[:6]):
        tm_c, tm_t = 52.0, (57.5 if i < 2 else 52.2)
        vals = [round(1.0 / (1.0 + math.exp((t - tm_c) / 3.0)) + rng.gauss(0, 0.01), 4) for t in (40,46,52,58,64,70)] + \
               [round(1.0 / (1.0 + math.exp((t - tm_t) / 3.0)) + rng.gauss(0, 0.01), 4) for t in (40,46,52,58,64,70)]
        tpp_rows.append([pr] + vals)
    write_tsv("tpp_matrix.tsv", ["protein"] + tpp_samples, tpp_rows)

if __name__ == "__main__":
    main()
