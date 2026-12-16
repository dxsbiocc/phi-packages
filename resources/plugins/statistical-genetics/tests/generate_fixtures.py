#!/usr/bin/env python3
"""Generate realistic sample fixtures for statistical-genetics plugin tests."""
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
    # Locus sumstats (25 SNPs) + LD matrix
    snps = [f"rs{20000+i}" for i in range(1, 26)]
    locus_rows = []
    for i, s in enumerate(snps):
        b = 0.25 if i == 3 else (0.18 if i == 4 else round(rng.gauss(0, 0.03), 4))
        se = 0.025
        p = max(1e-20, 2 * (1 - 0.5 * (1 + math.erf(abs(b / se) / math.sqrt(2)))))
        locus_rows.append([s, 1, 1000000 + i * 5000, "A", "G", round(rng.uniform(0.15, 0.45), 3), b, se, f"{p:.3e}", 50000, 0.98])
    write_tsv("locus_sumstats.tsv", ["SNP","CHR","BP","A1","A2","EAF","BETA","SE","P","N","INFO"], locus_rows)
    write_tsv("cohort2_sumstats.tsv", ["SNP","CHR","BP","A1","A2","EAF","BETA","SE","P","N","INFO"],
              [[r[0],r[1],r[2],r[3],r[4],r[5], round(r[6]*0.95+0.005,4), r[7], r[8], 40000, 0.97] for r in locus_rows])
    # Identity-dominant Toeplitz LD matrix
    ld_rows = [[s] + [round(0.75 ** abs(i - j), 4) for j in range(len(snps))] for i, s in enumerate(snps)]
    write_tsv("ld_matrix.tsv", ["SNP"] + snps, ld_rows)
    # LDSC scores
    write_tsv("ld_scores.tsv", ["SNP","CHR","BP","L2"], [[s, 1, 1000000 + i*5000, round(rng.uniform(5.0, 25.0), 3)] for i, s in enumerate(snps)])
    # TWAS weights
    write_tsv("twas_weights.tsv", ["GENE","SNP","A1","A2","WEIGHT"],
              [["PCSK9", snps[i], "A", "G", round(0.3 if i == 3 else rng.gauss(0, 0.08), 4)] for i in range(6)])
    # PRS cohort & genotype dosages (SNPs x samples with SNP, A1, A2 columns)
    sample_ids = [f"ID{i:03d}" for i in range(1, 61)]
    geno_rows = [[s, "A", "G"] + [rng.choice([0, 1, 2]) for _ in sample_ids] for s in snps]
    write_tsv("genotypes.tsv", ["SNP", "A1", "A2"] + sample_ids, geno_rows)
    coh_rows = []
    for i in range(1, 61):
        prs = round(rng.gauss(0, 1), 4)
        age = round(rng.uniform(40, 75), 1)
        y = 1 if (0.9 * prs + 0.03 * (age - 55) + rng.gauss(0, 0.8) > 0.2) else 0
        coh_rows.append([f"ID{i:03d}", prs, y, age, i % 2])
    write_tsv("prs_cohort.tsv", ["IID","PRS","case_status","age","sex"], coh_rows)

if __name__ == "__main__":
    main()
