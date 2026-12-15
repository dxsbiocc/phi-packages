#!/usr/bin/env python3
"""Generate realistic sample fixtures for methylation plugin tests."""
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
    samples = ["C1","C2","C3","C4","T1","T2","T3","T4"]
    write_tsv("sample_metadata.tsv", ["sample_id","group","batch","age"],
              [["C1","Control","B1",45],["C2","Control","B1",52],["C3","Control","B2",58],["C4","Control","B2",63],
               ["T1","Tumor","B1",48],["T2","Tumor","B1",55],["T3","Tumor","B2",61],["T4","Tumor","B2",67]])
    cpgs = [f"cg{i:08d}" for i in range(1, 61)]
    beta_rows, coord_rows = [], []
    for i, cg in enumerate(cpgs):
        base = 0.25 if i % 2 == 0 else 0.72
        sh = 0.25 if i < 10 else 0.0
        vals = [round(min(0.99, max(0.01, base + rng.gauss(0, 0.04))), 4) for _ in range(4)] + \
               [round(min(0.99, max(0.01, base + sh + rng.gauss(0, 0.04))), 4) for _ in range(4)]
        beta_rows.append([cg] + vals)
        coord_rows.append([cg, "chr1", 10000 + i * 200, 10001 + i * 200])
    write_tsv("beta_matrix.tsv", ["cpg_id"] + samples, beta_rows)
    write_tsv("probe_coords.tsv", ["cpg_id","chr","start","end"], coord_rows)
    write_tsv("dmrs.tsv", ["chr","start","end","delta_beta","fdr"],
              [["chr1",10000,10500,0.28,0.001],["chr1",20000,20500,0.31,0.002],["chr1",30000,30500,-0.25,0.003],["chr1",40000,40500,0.22,0.005]])
    write_tsv("all_tested_cpgs.tsv", ["chr","start","end","cpg_id"],
              [["chr1", i*10000+100, i*10000+200, f"cg{i:08d}"] for i in range(1, 21)])
    gtf = [f'chr1\ttest\tgene\t{i*10000}\t{i*10000+2000}\t.\t+\t.\tgene_id "G{i:02d}"; gene_name "GENE{i:02d}";' for i in range(1, 41)]
    (FX / "genes.gtf").write_text("\n".join(gtf) + "\n", encoding="utf-8")
    (FX / "pathways.gmt").write_text("METH_PW1\tNA\tGENE01\tGENE02\tGENE03\tGENE04\tGENE05\nMETH_PW2\tNA\tGENE11\tGENE12\tGENE13\tGENE14\tGENE15\n", encoding="utf-8")
    write_tsv("clock_coeffs.tsv", ["cpg_id","coef"], [[cpgs[i], round(rng.uniform(-2.0, 2.0), 3)] for i in range(10)])
    write_tsv("ref_panel.tsv", ["cpg_id","CD4T","CD8T","Mono"], [[cpgs[i], round(rng.uniform(0.1,0.9),3), round(rng.uniform(0.1,0.9),3), round(rng.uniform(0.1,0.9),3)] for i in range(30)])
    write_tsv("expr_matrix.tsv", ["gene"] + samples, [[f"GENE{i:02d}"] + [round(rng.gauss(8.0, 1.0), 3) for _ in samples] for i in range(1, 11)])
    write_tsv("gene_coords.tsv", ["gene","chr","start","end"], [[f"GENE{i:02d}", "chr1", 10000 + i * 500, 11000 + i * 500] for i in range(1, 11)])

if __name__ == "__main__":
    main()
