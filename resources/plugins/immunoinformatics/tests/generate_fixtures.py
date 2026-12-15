#!/usr/bin/env python3
"""Generate realistic sample fixtures for immunoinformatics plugin tests."""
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
    target_cdr3 = ["CASSLGQAYEQYF","CASSLGQAEQFF","CASSLGQANTGELFF","CASRLGQAYEQYF","CASSLGQAGDTQYF","CASSLGQANEAFF",
                   "CASSIRSSYEQYF","CASSQETQYF","CASSLVGTEAFF","CASSPGTDTQYF","CASSYSGNTIYF","CASSDRGTEAFF"]
    ref_cdr3 = ["CASSIRSSYEQYF","CASSQETQYF","CASSLVGTEAFF","CASSPGTDTQYF","CASSYSGNTIYF","CASSDRGTEAFF",
                "CASSFGGSYEQYF","CASSLRTGNTQYF","CASSKTGELFF","CASSVAGQETQYF","CASSDTRTEAFF","CASSQDGNEQFF",
                "CASSPTGTEAFF","CASSLGGSYEQYF","CASSPRGNTQYF","CASSMGGTEAFF","CASSKVGTEAFF","CASSYRGTEAFF",
                "CASSVTGNEQFF","CASSLGGQETQYF"]
    hdr = ["sample_id","locus","junction_aa","v_call","j_call","duplicate_count","productive"]
    write_tsv("target_tcr.tsv", hdr, [["T1","TRB",c,"TRBV5-1*01","TRBJ2-7*01",50-i*2,"TRUE"] for i,c in enumerate(target_cdr3)])
    write_tsv("reference_tcr.tsv", hdr, [["R1","TRB",c,"TRBV6-1*01","TRBJ2-1*01",30-i,"TRUE"] for i,c in enumerate(ref_cdr3)])
    rep_rows = []
    for s, mult in [("P1_PRE", 1), ("P1_POST", 3), ("P2_PRE", 1), ("P2_POST", 2)]:
        for i, c in enumerate(target_cdr3[:8]):
            rep_rows.append([s, "TRB", c, "TRBV5-1*01", "TRBJ2-7*01", (40 - i*3) * (mult if i < 3 else 1), "TRUE"])
    write_tsv("repertoire_cohort.tsv", hdr, rep_rows)
    write_tsv("repertoire_metadata.tsv", ["sample_id","group","patient_id"],
              [["P1_PRE","Pre","P1"],["P1_POST","Post","P1"],["P2_PRE","Pre","P2"],["P2_POST","Post","P2"]])
    germ = "CAGGTGCAGCTGGTGGAGTCTGGGGGAGGCGTGGTCCAGCCTGGGAGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTCAGTAGCTATGCTATGCACTGGGTCCGCCAGGCTCCAGGCAAGGGGCTGGAGTGGGTGGCA"
    bcr_hdr = ["sequence_id","sample_id","locus","v_call","j_call","junction_aa","sequence_alignment","germline_alignment","c_call","productive","duplicate_count"]
    bcr_rows = []
    for i in range(8):
        seq = list(germ)
        for pos in range(10, 10 + i*2, 2):
            seq[pos] = "T" if seq[pos] != "T" else "A"
        bcr_rows.append([f"BCR_{i:02d}", "S1", "IGH", "IGHV3-30*01", "IGHJ4*02", "CARDRGYYFDYW", "".join(seq), germ, "IGHM" if i < 3 else "IGHG1", "TRUE", 10+i])
    write_tsv("bcr_rearrangements.tsv", bcr_hdr, bcr_rows)
    write_tsv("hla_calls.tsv", ["sample_id","A1","A2","B1","B2","C1","C2"],
              [["S1","HLA-A*02:01","HLA-A*01:01","HLA-B*07:02","HLA-B*08:01","HLA-C*07:01","HLA-C*07:02"],
               ["S2","HLA-A*02:01","HLA-A*24:02","HLA-B*44:02","HLA-B*35:01","HLA-C*04:01","HLA-C*05:01"]])
    write_tsv("neoantigen_candidates.tsv",
              ["sample_id","gene","mutation","mt_peptide","wt_peptide","hla_allele","ic50_mt_nm","ic50_wt_nm","tpm","vaf"],
              [["S1","KRAS","G12D","VVGADGVGK","VVGAGGVGK","HLA-A*11:01",42.0,1850.0,38.5,0.42],
               ["S1","TP53","R175H","HMTEVVRHC","HMTEVVRRC","HLA-A*02:01",18.5,920.0,65.2,0.55],
               ["S1","TTN","A100V","AAAVLLLLK","AAAALLLLK","HLA-A*02:01",2400.0,2100.0,0.4,0.12]])

if __name__ == "__main__":
    main()
