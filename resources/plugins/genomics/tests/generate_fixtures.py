#!/usr/bin/env python3
"""Generate realistic sample fixtures for genomics plugin tests."""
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
    FX.mkdir(parents=True, exist_ok=True)
    # Somatic MAF (10 tumor samples, TP53/KRAS/PIK3CA recurrent drivers)
    maf_hdr = ["Hugo_Symbol","Chromosome","Start_Position","End_Position","Variant_Classification","Variant_Type","Reference_Allele","Tumor_Seq_Allele2","Tumor_Sample_Barcode","t_alt_count","t_ref_count","VAF","TriNuc_Context"]
    maf_rows = []
    genes = [("TP53","chr17",7674220,"Missense_Mutation","C","T","A[C>T]G"),
             ("KRAS","chr12",25245350,"Missense_Mutation","C","A","T[C>A]A"),
             ("PIK3CA","chr3",179218303,"Missense_Mutation","G","A","T[C>T]A"),
             ("TTN","chr2",178525989,"Silent","C","T","G[C>T]G")]
    for si in range(1, 11):
        sb = f"TUMOR_{si:02d}"
        for gi, (g, ch, pos, vc, ref, alt, ctx) in enumerate(genes):
            if (gi == 0 and si <= 7) or (gi == 1 and si <= 5) or (gi == 2 and si >= 5) or gi == 3:
                alt_c = rng.randint(15, 40)
                ref_c = rng.randint(40, 80)
                maf_rows.append([g, ch, pos+si, pos+si, vc, "SNP", ref, alt, sb, alt_c, ref_c, round(alt_c/(alt_c+ref_c), 3), ctx])
    write_tsv("somatic.maf", maf_hdr, maf_rows)
    write_tsv("clinical.tsv", ["Tumor_Sample_Barcode","group","purity"],
              [[f"TUMOR_{si:02d}", "Responder" if si <= 5 else "NonResponder", round(rng.uniform(0.45, 0.85), 2)] for si in range(1, 11)])
    # CNV segments (with allele-specific nMajor/nMinor for HRD scoring)
    seg_rows = [[f"TUMOR_{si:02d}", "chr17", 1000000, 20000000, 500, -0.65 if si <= 5 else 0.05, 1, 0 if si <= 5 else 1] for si in range(1, 11)] + \
               [[f"TUMOR_{si:02d}", "chr8", 10000000, 45000000, 800, 0.85 if si >= 5 else 0.1, 3 if si >= 5 else 1, 1] for si in range(1, 11)]
    write_tsv("segments.seg", ["Sample","Chromosome","Start","End","Num_Probes","Segment_Mean","nMajor","nMinor"], seg_rows)
    # Somatic VCF
    vcf = [
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_01\tNORMAL_01",
        "chr17\t7674220\t.\tC\tT\t150\tPASS\t.\tGT:AD\t0/1:60,25\t0/0:80,0",
        "chr12\t25245350\t.\tC\tA\t140\tPASS\t.\tGT:AD\t0/1:55,22\t0/0:75,0",
    ]
    (FX / "somatic.vcf").write_text("\n".join(vcf) + "\n", encoding="utf-8")

if __name__ == "__main__":
    main()
