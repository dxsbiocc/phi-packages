#!/usr/bin/env python3
"""Generate realistic sample fixtures for mendelian-randomization plugin tests."""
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
    exp_rows, out_rows, harm_rows, mvmr_rows = [], [], [], []
    for i in range(1, 21):
        rsid = f"rs{100000+i}"
        chrom, pos = 1, 1000000 + i * 250000
        bx = round(0.08 + rng.uniform(0.02, 0.12), 4)
        sex = round(rng.uniform(0.012, 0.020), 4)
        px = 1e-12
        by = round(0.45 * bx + rng.gauss(0, 0.015), 4)
        sey = round(rng.uniform(0.018, 0.028), 4)
        py = max(1e-10, 2 * (1 - 0.5 * (1 + math.erf(abs(by / sey) / math.sqrt(2)))))
        eaf = round(rng.uniform(0.15, 0.45), 3)
        exp_rows.append([rsid, chrom, pos, "A", "G", eaf, bx, sex, f"{px:.2e}", 100000])
        out_rows.append([rsid, chrom, pos, "A", "G", eaf, by, sey, f"{py:.3e}", 120000])
        harm_rows.append([rsid, chrom, pos, "A", "G", eaf, bx, sex, f"{px:.2e}", by, sey, f"{py:.3e}", 100000, 120000])
        bx2 = round(0.05 + rng.uniform(0.01, 0.09), 4)
        mvmr_rows.append([rsid, bx, sex, bx2, sex, by, sey])
    write_tsv("exposure_gwas.tsv", ["SNP","CHR","BP","EA","OA","EAF","BETA","SE","P","N"], exp_rows)
    write_tsv("outcome_gwas.tsv", ["SNP","CHR","BP","EA","OA","EAF","BETA","SE","P","N"], out_rows)
    write_tsv("harmonized_mr.tsv", ["SNP","CHR","BP","EA","OA","EAF","beta_exposure","se_exposure","p_exposure","beta_outcome","se_outcome","p_outcome","n_exposure","n_outcome"], harm_rows)
    write_tsv("mvmr_input.tsv", ["SNP","beta_LDL","se_LDL","beta_HDL","se_HDL","beta_outcome","se_outcome"], mvmr_rows)
    write_tsv("mediation_input.tsv", ["step","beta","se"], [["total",0.45,0.06],["xm",0.50,0.05],["my",0.35,0.05]])

if __name__ == "__main__":
    main()
