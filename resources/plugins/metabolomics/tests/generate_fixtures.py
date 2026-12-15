#!/usr/bin/env python3
"""Deterministic fixture generator for metabolomics plugin tests (pure stdlib)."""
from __future__ import annotations
import math, random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "fixtures"

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(42)

    samples = (
        [("BLK_1", "Blank", "B1", 1), ("BLK_2", "Blank", "B1", 16)]
        + [("QC_1", "QC", "B1", 2), ("QC_2", "QC", "B1", 6), ("QC_3", "QC", "B1", 11), ("QC_4", "QC", "B1", 15)]
        + [(f"CTRL_{i}", "Control", "B1", 2 + i) for i in range(1, 6)]
        + [(f"CASE_{i}", "Case", "B1", 9 + i) for i in range(1, 6)]
    )
    samples.sort(key=lambda x: x[3])
    sids = [s[0] for s in samples]

    m_rows = ["sample_id\tgroup\tbatch\tinjection_order"]
    for sid, grp, b, order in samples:
        m_rows.append(f"{sid}\t{grp}\t{b}\t{order}")
    (OUT / "sample_metadata.tsv").write_text("\n".join(m_rows) + "\n")

    # 24 realistic LC-MS features
    base_compounds = [
        ("C00031", "D-Glucose", "C6H12O6", 180.0634, 1.2),
        ("C00022", "Pyruvate", "C3H4O3", 88.0160, 1.8),
        ("C00186", "L-Lactate", "C3H6O3", 90.0317, 2.1),
        ("C00158", "Citrate", "C6H8O7", 192.0270, 2.5),
        ("C00042", "Succinate", "C4H6O4", 118.0266, 2.9),
        ("C00122", "Fumarate", "C4H4O4", 116.0110, 3.2),
        ("C00149", "L-Malate", "C4H6O5", 134.0215, 3.5),
        ("C00025", "L-Glutamate", "C5H9NO4", 147.0532, 3.9),
        ("C00064", "L-Glutamine", "C5H10N2O3", 146.0691, 4.1),
        ("C00041", "L-Alanine", "C3H7NO2", 89.0477, 4.4),
        ("C00078", "L-Tryptophan", "C11H12N2O2", 204.0899, 5.2),
        ("C00079", "L-Phenylalanine", "C9H11NO2", 165.0790, 5.6),
    ]
    f_rows = ["feature_id\tmz\trt\t" + "\t".join(sids)]
    u_rows = ["feature_id\tmz\trt\tcompound_id\tlog2fc\tpvalue\tpadj"]
    for i in range(24):
        cid, name, form, mass, rt = base_compounds[i % len(base_compounds)]
        mz = round(mass + 1.007276 + (0.0 if i < 12 else 21.9819), 4)
        rt_i = round(rt + (0.0 if i < 12 else 0.05), 2)
        fid = f"FT_{i+1:03d}"
        vals = []
        for sid, grp, b, order in samples:
            drift = 1.0 + 0.015 * order
            if grp == "Blank":
                v = max(10.0, rng.gauss(50.0, 10.0))
            elif grp == "QC":
                v = max(100.0, rng.gauss(10000.0 * drift, 350.0))
            elif grp == "Case":
                fc = 2.4 if i < 8 else 1.0
                v = max(100.0, rng.gauss(10000.0 * fc * drift, 900.0))
            else:
                v = max(100.0, rng.gauss(10000.0 * drift, 900.0))
            vals.append(f"{v:.2f}")
        f_rows.append(f"{fid}\t{mz}\t{rt_i}\t" + "\t".join(vals))
        lfc = round(1.25 if i < 8 else rng.gauss(0, 0.2), 3)
        pv = 0.001 * (i + 1) if i < 8 else round(rng.uniform(0.15, 0.9), 4)
        padj = min(1.0, round(pv * 3.0, 4))
        u_rows.append(f"{fid}\t{mz}\t{rt_i}\t{cid}\t{lfc}\t{pv}\t{padj}")
    (OUT / "feature_table.tsv").write_text("\n".join(f_rows) + "\n")
    (OUT / "univariate_table.tsv").write_text("\n".join(u_rows) + "\n")

    c_rows = ["compound_id\tname\tformula\texact_mass\tkegg_id\trt"]
    for cid, name, form, mass, rt in base_compounds:
        c_rows.append(f"{cid}\t{name}\t{form}\t{mass}\t{cid}\t{rt}")
    (OUT / "compound_db.tsv").write_text("\n".join(c_rows) + "\n")

    p_rows = ["pathway_id\tpathway_name\tcompound_id"]
    for cid in ["C00031", "C00022", "C00186", "C00041"]:
        p_rows.append(f"hsa00010\tGlycolysis\t{cid}")
    for cid in ["C00158", "C00042", "C00122", "C00149", "C00022"]:
        p_rows.append(f"hsa00020\tTCA_cycle\t{cid}")
    for cid in ["C00025", "C00064", "C00041", "C00078", "C00079"]:
        p_rows.append(f"hsa00250\tAmino_acid_metabolism\t{cid}")
    (OUT / "pathway_map.tsv").write_text("\n".join(p_rows) + "\n")

    # MS2 MGF query & library
    mgf_q = (
        "BEGIN IONS\nTITLE=FT_001\nPEPMASS=181.0707\nRTINSECONDS=72\nCHARGE=1+\n"
        "85.0284 420\n127.0390 800\n145.0495 1000\n163.0601 650\nEND IONS\n"
    )
    mgf_lib = (
        "BEGIN IONS\nTITLE=D-Glucose\nNAME=D-Glucose\nPEPMASS=181.0707\nRTINSECONDS=72\nCHARGE=1+\n"
        "85.0284 400\n127.0390 820\n145.0495 990\n163.0601 640\nEND IONS\n"
    )
    (OUT / "ms2_query.mgf").write_text(mgf_q)
    (OUT / "ms2_library.mgf").write_text(mgf_lib)

    # Isotope tracing table
    iso_sids = [f"CTRL_{i}" for i in range(1, 6)] + [f"CASE_{i}" for i in range(1, 6)]
    iso_rows = ["metabolite\tisotopologue\tn_atoms\t" + "\t".join(iso_sids)]
    for met, natoms in [("Lactate", 3), ("Citrate", 6)]:
        for m in range(natoms + 1):
            vals = []
            for s in iso_sids:
                base = 0.7 if m == 0 else (0.22 if m == natoms and s.startswith("CASE") else 0.04)
                vals.append(f"{max(1.0, rng.gauss(base * 10000, 150)):.2f}")
            iso_rows.append(f"{met}\tM+{m}\t{natoms}\t" + "\t".join(vals))
    (OUT / "isotope_table.tsv").write_text("\n".join(iso_rows) + "\n")

    # Empty mzml dir placeholder for mb_xcms
    (OUT / "mzml_dir").mkdir(exist_ok=True)

if __name__ == "__main__":
    main()
