#!/usr/bin/env python3
"""Generate realistic sample fixtures for clinical-germline plugin tests."""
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
    FX.mkdir(parents=True, exist_ok=True)
    # Trio VCF
    vcf = [
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic Depths\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tFATHER\tMOTHER",
        "chr17\t43094464\trs80357906\tG\tA\t250\tPASS\tAF=0.00001\tGT:DP:GQ:AD\t0/1:45:99:22,23\t0/0:42:99:42,0\t0/0:48:99:48,0",
        "chr7\t117559590\trs113993960\tATCT\tA\t300\tPASS\tAF=0.012\tGT:DP:GQ:AD\t1/1:50:99:0,50\t0/1:44:99:22,22\t0/1:46:99:23,23",
        "chr1\t100000\t.\tC\tT\t180\tPASS\tAF=0.001\tGT:DP:GQ:AD\t1/1:40:99:0,40\t0/1:40:99:20,20\t0/1:40:99:20,20",
        "chr1\t150000\t.\tG\tA\t190\tPASS\tAF=0.002\tGT:DP:GQ:AD\t1/1:40:99:0,40\t0/1:40:99:20,20\t0/1:40:99:20,20",
        "chrM\t3243\t.\tA\tG\t220\tPASS\tAF=0.0001\tGT:DP:GQ:AD\t0/1:500:99:200,300\t0/0:480:99:480,0\t0/1:460:99:380,80",
    ]
    (FX / "trio.vcf").write_text("\n".join(vcf) + "\n", encoding="utf-8")
    # Annotated germline variants table
    write_tsv("variants.tsv",
              ["chrom","pos","ref","alt","gene","consequence","gnomad_af","cadd","revel","clinvar","inheritance","proband_gt","father_gt","mother_gt","dp","gq","case_ac","ctrl_ac","case_an","ctrl_an"],
              [["chr17",43094464,"G","A","BRCA1","stop_gained",0.00001,38.0,0.92,"Pathogenic","de_novo","0/1","0/0","0/0",45,99,5,0,200,200],
               ["chr7",117559590,"ATCT","A","CFTR","inframe_deletion",0.012,24.0,0.78,"Pathogenic","recessive","1/1","0/1","0/1",50,99,4,1,200,200],
               ["chr1",55516888,"C","T","PCSK9","missense_variant",0.0002,26.5,0.81,"Likely_pathogenic","dominant","0/1","0/1","0/0",38,95,3,0,200,200],
               ["chr2",179434146,"A","G","TTN","synonymous_variant",0.25,4.2,0.08,"Benign","dominant","0/1","0/1","0/0",42,99,45,48,200,200]])
    write_tsv("sv_calls.tsv", ["chrom","start","end","svtype","gene","af","qual"],
              [["chr17",43044295,43125483,"DEL","BRCA1",0.00005,120],["chr2",100000,150000,"DUP","INTERGENIC",0.08,80]])
    write_tsv("pgx_genotypes.tsv", ["sample_id","gene","rsid","genotype"],
              [["PROBAND","CYP2C19","rs4244285","G/A"],["PROBAND","CYP2C19","rs12248560","C/C"],
               ["PROBAND","SLCO1B1","rs4149056","T/C"],["PROBAND","DPYD","rs3918290","C/C"]])

if __name__ == "__main__":
    main()
