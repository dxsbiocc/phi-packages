#!/usr/bin/env python3
"""Generate realistic sample fixtures for wetlab-assay plugin tests."""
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
    std_rows = [[c, round(0.08 + (2.4 - 0.08) / (1.0 + (c / 15.0) ** (-1.15)) + rng.gauss(0, 0.015), 4), rep]
                for c in [0.1, 0.5, 2.0, 8.0, 32.0, 128.0, 512.0] for rep in (1, 2)]
    write_tsv("elisa_standards.tsv", ["conc","signal","replicate"], std_rows)
    write_tsv("elisa_unknowns.tsv", ["sample_id","signal","dilution"], [["U1",0.85,2],["U2",1.62,2],["U3",2.05,4]])
    plate_rows = []
    for r in "ABCDEFGH":
        for c in range(1, 13):
            wt, sig = ("pos", 100.0+rng.gauss(0,3)) if c==1 else (("neg", 10.0+rng.gauss(0,1.5)) if c==12 else ("sample", 92.0 if (r=="D" and c in (5,6)) else 15.0+rng.gauss(0,4)))
            plate_rows.append(["Plate1", f"{r}{c:02d}", r, c, wt, f"CMP_{r}{c:02d}", round(sig, 2)])
    write_tsv("plate_qc.tsv", ["plate","well","row","col","well_type","compound_id","signal"], plate_rows)
    write_tsv("enzyme_kinetics.tsv", ["substrate_conc","inhibitor_conc","velocity"],
              [[s, inh, round((120.0*s)/(8.0*(1.0+inh/10.0)+s)+rng.gauss(0,0.8), 3)] for s in [0.5,1,2,5,10,25,50,100] for inh in [0.0,5.0,20.0]])
    spr_rows = []
    ka, kd, rmax = 1e5, 0.015, 100.0
    for conc_nm in [5.0, 15.0, 45.0, 135.0]:
        kobs = ka * (conc_nm * 1e-9) + kd
        req = rmax * (ka * conc_nm * 1e-9) / kobs
        r60 = req * (1.0 - math.exp(-kobs * 60.0))
        for t in range(0, 151, 5):
            val = req * (1.0 - math.exp(-kobs * t)) if t <= 60 else r60 * math.exp(-kd * (t - 60.0))
            spr_rows.append([t, conc_nm, round(val + rng.gauss(0, 0.3), 3)])
    write_tsv("spr_sensorgrams.tsv", ["time_s","conc_nM","response_ru"], spr_rows)
    write_tsv("growth_curve.tsv", ["time","condition","replicate","od600"],
              [[t, cond, f"R{rep}", round(0.05 + 1.15/(1.0+math.exp(-mu*(t-(8.0 if cond=="WT" else 13.0))))+rng.gauss(0,0.01), 4)]
               for cond, mu in [("WT", 0.45), ("Drug_1uM", 0.22)] for rep in (1,2,3) for t in [0,2,4,6,8,10,12,16,20,24]])
    write_tsv("thermal_shift.tsv", ["temp_c","condition","replicate","fluorescence"],
              [[temp, cond, f"R{rep}", round(100.0 + 900.0/(1.0+math.exp(-(temp-tm)/1.8))+rng.gauss(0,4.0), 2)]
               for cond, tm in [("DMSO", 54.0), ("Ligand", 59.5)] for rep in (1,2,3) for temp in range(30, 86)])
    et, ki_app = 10.0, 2.5
    write_tsv("tight_binding.tsv", ["conc","group","response"],
              [[c, "CompoundA", round(100.0*(1.0-((et+c+ki_app)-math.sqrt((et+c+ki_app)**2-4*et*c))/(2*et))+rng.gauss(0,0.8), 3)]
               for c in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 250.0]])
    write_tsv("qpcr_cq.tsv", ["sample_id","group","gene","cq"],
              [[f"{grp}_{rep}", grp, g, round(cq + rng.gauss(0, 0.15), 3)]
               for grp in ("Control", "Treated") for rep in (1,2,3)
               for g, cq in [("ACTB", 18.2), ("GAPDH", 19.1), ("IFNG", 24.5 if grp=="Control" else 20.8), ("IL6", 25.0 if grp=="Control" else 22.1)]])

if __name__ == "__main__":
    main()
