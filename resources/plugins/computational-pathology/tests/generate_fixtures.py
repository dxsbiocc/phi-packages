#!/usr/bin/env python3
"""Generate realistic sample fixtures for computational-pathology plugin tests."""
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
    slide_defs = [
        ("SL01","PT01",0),("SL02","PT01",0),("SL03","PT02",0),("SL04","PT03",0),
        ("SL05","PT04",0),("SL06","PT05",0),("SL07","PT06",1),("SL08","PT06",1),
        ("SL09","PT07",1),("SL10","PT08",1),("SL11","PT09",1),("SL12","PT10",1),
    ]
    write_tsv("slide_labels.tsv", ["slide_id","patient_id","grade_high","os_months","event"],
              [[s,p,y, round(rng.uniform(12,60) if y==0 else rng.uniform(4,28),1), y] for s,p,y in slide_defs])
    t_rows = []
    for s, _, y in slide_defs:
        sh = 0.25 if y == 1 else 0.0
        for ti in range(10):
            t_rows.append([
                f"{s}_T{ti:02d}", s, ti*256, (ti%3)*256,
                round(0.45+sh+rng.gauss(0,0.03), 5),
                round(0.32-0.1*sh+rng.gauss(0,0.025), 5),
                round(0.18+0.15*sh+rng.gauss(0,0.02), 5),
                round(1.6+0.6*sh+rng.gauss(0,0.08), 5),
            ])
    write_tsv("tile_features.tsv",
              ["tile_id","slide_id","x_um","y_um","hema_od_mean","eosin_od_mean","nuclear_area_frac","texture_entropy"],
              t_rows)
    qc_rows = []
    for i in range(16):
        is_bad = i in (14, 15)
        qc_rows.append([
            f"SL01_T{i:02d}", "SL01",
            round(0.05 if is_bad else rng.uniform(0.65, 0.92), 3),
            round(0.92 if is_bad else rng.uniform(0.03, 0.15), 3),
            round(8.0 if is_bad else rng.uniform(95.0, 210.0), 2),
            round(rng.uniform(165, 195), 1), round(rng.uniform(115, 145), 1), round(rng.uniform(155, 185), 1),
        ])
    write_tsv("tile_qc.tsv", ["tile_id","slide_id","tissue_frac","blank_frac","blur_score","mean_r","mean_g","mean_b"], qc_rows)
    write_tsv("landmarks.tsv", ["src_x","src_y","dst_x","dst_y"],
              [[0.0,0.0,10.0,20.0],[100.0,0.0,110.0,20.0],[0.0,100.0,10.0,120.0],[100.0,100.0,110.0,120.0],[50.0,50.0,60.0,70.0]])
    write_tsv("coords_table.tsv", ["tile_id","x_um","y_um"], [[f"T{i}", i*20.0, i*15.0] for i in range(8)])
    write_tsv("spots.tsv", ["spot_id","x_um","y_um"], [[f"SPOT_{i:02d}", (i%5)*256.0, (i//5)*256.0] for i in range(15)])
    write_tsv("spot_expression.tsv", ["spot_id","MKI67","COL1A1","ACTB"],
              [[f"SPOT_{i:02d}", round(2.0+0.3*(i%5)+rng.gauss(0,0.1),4), round(5.0-0.25*(i%5)+rng.gauss(0,0.1),4), round(rng.uniform(1,3),4)] for i in range(15)])
    write_tsv("spot_pathology.tsv", ["spot_id","nuclear_area_frac","hema_od_mean"],
              [[f"SPOT_{i:02d}", round(0.2+0.08*(i%5)+rng.gauss(0,0.01),4), round(0.5+rng.gauss(0,0.05),4)] for i in range(15)])
    write_tsv("idc_cohort/manifest_meta.tsv", ["slide_id","patient_id","stain"], [["SL01","PT01","H&E"]])

if __name__ == "__main__":
    main()
