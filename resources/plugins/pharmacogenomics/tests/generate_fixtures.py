#!/usr/bin/env python3
"""Generate realistic sample fixtures for pharmacogenomics plugin tests."""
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
    genes = [f"GENE{i:02d}" for i in range(1, 21)]
    train_s = [f"CL{i:02d}" for i in range(1, 25)]
    clin_s = [f"PT{i:02d}" for i in range(1, 9)]
    t_mat = {g: [round(rng.gauss(8.0, 1.2), 4) for _ in train_s] for g in genes}
    t_mat["GENE01"][0] = ""  # missing value for leak-free median imputation check
    t_mat["GENE02"][5] = ""
    write_tsv("train_expr.tsv", ["gene"] + train_s, [[g] + t_mat[g] for g in genes])
    c_mat = {g: [round(rng.gauss(8.0, 1.2), 4) for _ in clin_s] for g in genes}
    c_mat["GENE01"][1] = ""
    write_tsv("clinical_expr.tsv", ["gene"] + clin_s, [[g] + c_mat[g] for g in genes])
    resp = []
    for idx, s in enumerate(train_s):
        g1 = 8.0 if t_mat["GENE01"][idx] == "" else float(t_mat["GENE01"][idx])
        g3 = float(t_mat["GENE03"][idx])
        resp.append([s, round(-0.9*g1 + 0.6*g3 + rng.gauss(0, 0.35), 4), round(0.7*g3 + rng.gauss(0, 0.4), 4)])
    write_tsv("train_response.tsv", ["sample_id","Erlotinib","Olaparib"], resp)
    # Biomarker features + drug response long table
    write_tsv("biomarker_features.tsv", ["sample_id","EGFR_mut","BRCA1_mut","TP53_mut"],
              [[s, 1 if i < 10 else 0, 1 if 8 <= i < 16 else 0, 1 if i % 2 == 0 else 0] for i, s in enumerate(train_s)])
    write_tsv("drug_response_long.tsv", ["sample_id","drug","ic50"],
              [[s, "Erlotinib", round(0.2 if i < 10 else 5.5, 3)] for i, s in enumerate(train_s)] +
              [[s, "Olaparib", round(0.5 if 8 <= i < 16 else 8.0, 3)] for i, s in enumerate(train_s)])
    # Dose-response curves
    dr_rows = [[s, "Erlotinib", d, round(100.0 / (1.0 + (d / (0.8 if s == "CL01" else 6.0)) ** 1.2) + rng.gauss(0, 1.5), 2)]
               for s in ("CL01", "CL02") for d in [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]]
    write_tsv("dose_response.tsv", ["sample_id","compound","dose","viability"], dr_rows)
    # HTS plate QC
    plate_rows = [["P1", f"{r}{c:02d}", r, c, "pos" if c == 1 else ("neg" if c == 12 else "sample"), round((10 if c == 1 else (95 if c == 12 else 88)) + rng.gauss(0, 3), 2)]
                  for r in "ABCDEFGH" for c in range(1, 13)]
    write_tsv("hts_plates.tsv", ["plate","well","row","col","well_type","value"], plate_rows)
    # NCA PK data
    pk_rows = [[f"SUBJ{s}", grp, t, round((120.0 if grp == "Ref" else 115.0) * math.exp(-0.18 * t) + rng.gauss(0, 1.0), 3)]
               for grp in ("Ref", "Test") for s in range(1, 5) for t in [0.25, 0.5, 1, 2, 4, 8, 12, 24]]
    write_tsv("pk_data.tsv", ["subject_id","group","time","conc"], pk_rows)
    # PKPD link
    write_tsv("pkpd_data.tsv", ["time","conc","effect"],
              [[t, c, round(5.0 + 90.0 * (c**1.3) / (15.0**1.3 + c**1.3) + rng.gauss(0, 1.2), 3)]
               for t, c in zip([0.5,1,2,4,6,8,12,24], [0.1,0.5,1,3,10,30,100,300])])
    # Synergy 5x5 matrix
    syn_rows = [["CL01", da, db, round(max(1.0, 100.0 / (1.0 + (da/2.0 + db/3.0 + 0.5*da*db))), 2)]
                for da in [0.0, 0.5, 1.0, 2.0, 4.0] for db in [0.0, 0.5, 1.0, 2.0, 4.0]]
    write_tsv("synergy_matrix.tsv", ["sample_id","dose_a","dose_b","viability"], syn_rows)

if __name__ == "__main__":
    main()
