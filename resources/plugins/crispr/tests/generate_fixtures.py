#!/usr/bin/env python3
"""Generate realistic sample fixtures for crispr plugin tests."""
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
    target_seq = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTGTCCCTTCCCAGAAAACCTACCAGGGCAGCTACGGTTTCCGTCTGGGCTTCTTGCATTCTGGGACAGCCAAGTCTGTGACTTGCACGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGCGCTGCTCAGATAGCGATGGTCTGGCCCCTCCTCAGCATCTTATCCGAGTGGAAGGAAATTTGCGTGTGGAGTATTTGGATGACAGAAACACTTTTCGACATAGTGTGGTGGTGCCCTATGAGCCGCCTGAGGTTGGCTCTGACTGTACCACCATCCACTACAACTACATGTGTAACAGTTCCTGCATGGGCGGCATGAACCGGAGGCCCATCCTCACCATCATCACACTGGAAGACTCCAGTGGTAATCTACTGGGACGGAACAGCTTTGAGGTGCGTGTTTGTGCCTGTCCTGGGAGAGACCGGCGCACAGAGGAAGAGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAGCACTGCCCAACAACACCAGCTCCTCTCCCCAGCCAAAGAAGAAACCACTGGATGGAGAATATTTCACCCTTCAGATCCGTGGGCGTGAGCGCTTCGAGATGTTCCGAGAGCTGAATGAGGCCTTGGAACTCAAGGATGCCCAGGCTGGGAAGGAGCCAGGGGGGAGCAGGGCTCACTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTCCCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGA"
    FX.mkdir(parents=True, exist_ok=True)
    (FX / "tp53_exon.fa").write_text(f">TP53_CDS\n{target_seq}\n", encoding="utf-8")
    (FX / "ref_genome.fa").write_text(f">chr17\n{target_seq}\n>chr1_offtarget\n{target_seq[:200]}A{target_seq[201:400]}\n", encoding="utf-8")
    write_tsv("guides.tsv", ["sgRNA","gene","sequence"],
              [["TP53_g1","TP53","GTCGAGCCCCCTCTGAGTCA"],["TP53_g2","TP53","CCATTGTTCAATATCGTCCG"],
               ["BRCA1_g1","BRCA1","GCTACCGGAACCAGGGATGA"],["NTC_01","NTC","ACGGAGGCTAAGCGTCGCAA"]])
    lib_rows = [[f"G{i:02d}_sg{j}", f"GENE{i:02d}", "".join(rng.choice("ACGT") for _ in range(20))] for i in range(1,11) for j in range(1,5)]
    lib_rows += [[f"NTC_sg{j}", "NTC", "".join(rng.choice("ACGT") for _ in range(20))] for j in range(1,5)]
    write_tsv("sgrna_library.tsv", ["sgRNA","gene","sequence"], lib_rows)
    cnt_rows = []
    for i in range(1, 26):
        gene = "ESS_RPL5" if i == 1 else ("SENS_PARP1" if i == 2 else f"GENE{i:02d}")
        for j in range(1, 5):
            base = rng.randint(400, 900)
            drop = 0.2 if i in (1, 2) else rng.uniform(0.85, 1.15)
            cnt_rows.append([f"{gene}_sg{j}", gene, base, int(base*rng.uniform(0.9,1.1)), int(base*drop), int(base*drop*rng.uniform(0.9,1.1))])
    for j in range(1, 9):
        base = rng.randint(450, 800)
        cnt_rows.append([f"NTC_sg{j}", "NTC", base, int(base*1.02), int(base*0.98), int(base*1.01)])
    write_tsv("screen_counts.tsv", ["sgRNA","Gene","Ctrl_1","Ctrl_2","Treat_1","Treat_2"], cnt_rows)
    gi_rows = []
    genes = ["PARP1","BRCA1","ATM","ATR","TP53"]
    for a in genes:
        for j in range(1, 4):
            gi_rows.append([f"{a}_NTC_{j}", a, "NTC", round(-0.5 + rng.gauss(0,0.08), 3), round(-0.48 + rng.gauss(0,0.08), 3)])
    for idx_a, a in enumerate(genes):
        for b in genes[idx_a+1:]:
            syn = -1.6 if {a,b} == {"PARP1","BRCA1"} else 0.0
            for j in range(1, 4):
                gi_rows.append([f"{a}_{b}_{j}", a, b, round(-1.0 + syn + rng.gauss(0,0.08), 3), round(-1.0 + syn + rng.gauss(0,0.08), 3)])
    for j in range(1, 5):
        gi_rows.append([f"NTC_NTC_{j}", "NTC", "NTC", round(rng.gauss(0,0.05), 3), round(rng.gauss(0,0.05), 3)])
    write_tsv("dual_guide_gi.tsv", ["construct_id","gene_a","gene_b","LFC_rep1","LFC_rep2"], gi_rows)
    amp = "GCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCT"
    write_tsv("alleles_frequency.tsv", ["Aligned_Sequence","Reference_Sequence","Unedited","n_deleted","n_inserted","n_mutated","#Reads","%Reads"],
              [[amp, amp, "True", 0, 0, 0, 620, 62.0],
               [amp[:26] + "---" + amp[29:], amp, "False", 3, 0, 0, 280, 28.0],
               [amp[:27] + "A" + amp[28:], amp, "False", 0, 0, 1, 100, 10.0]])

if __name__ == "__main__":
    main()
