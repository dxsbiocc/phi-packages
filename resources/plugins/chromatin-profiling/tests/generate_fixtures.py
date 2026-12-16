#!/usr/bin/env python3
"""Generate realistic sample fixtures for chromatin-profiling plugin tests."""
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
    # narrowPeak BED files
    for name in ("ctrl_1", "ctrl_2", "treat_1", "treat_2"):
        lines = [f"chr1\t{10000+i*5000}\t{10600+i*5000}\tpeak_{i}\t{200+i*15}\t.\t{3.5+i*0.2:.2f}\t{6.0+i*0.3:.2f}\t{4.0+i*0.2:.2f}\t300" for i in range(25)]
        (FX / f"{name}.narrowPeak").write_text("\n".join(lines) + "\n", encoding="utf-8")
    write_tsv("sample_sheet.tsv", ["SampleID","Condition","Replicate","Peaks","PeakCaller"],
              [["ctrl_1","Control",1,str(FX/"ctrl_1.narrowPeak"),"narrow"],
               ["ctrl_2","Control",2,str(FX/"ctrl_2.narrowPeak"),"narrow"],
               ["treat_1","Treated",1,str(FX/"treat_1.narrowPeak"),"narrow"],
               ["treat_2","Treated",2,str(FX/"treat_2.narrowPeak"),"narrow"]])
    write_tsv("spikein_metadata.tsv", ["sample_id","group","spikein_reads"],
              [["ctrl_1","Control",10000],["ctrl_2","Control",10500],["treat_1","Treated",5000],["treat_2","Treated",5200]])
    cnt_rows = [[f"chr1:{10000+i*5000}-{10600+i*5000}", rng.randint(50,150), rng.randint(50,150),
                 rng.randint(150,350) if i < 10 else rng.randint(50,150), rng.randint(150,350) if i < 10 else rng.randint(50,150)] for i in range(25)]
    write_tsv("peak_counts.tsv", ["peak_id","ctrl_1","ctrl_2","treat_1","treat_2"], cnt_rows)
    gtf = []
    for i in range(25):
        s, e = 10000 + i * 5000, 12000 + i * 5000
        gid, tid, gname = f"G{i:02d}", f"T{i:02d}", f"GENE{i:02d}"
        gtf.append(f'chr1\ttest\tgene\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; gene_name "{gname}";')
        gtf.append(f'chr1\ttest\ttranscript\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; gene_name "{gname}";')
        gtf.append(f'chr1\ttest\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}"; exon_number "1"; gene_name "{gname}";')
    (FX / "genes.gtf").write_text("\n".join(gtf) + "\n", encoding="utf-8")
    (FX / "ref_chr1.fa").write_text(">chr1\n" + ("ACGTCACGTGTTTCCGGGAA" * 10000) + "\n", encoding="utf-8")

if __name__ == "__main__":
    main()
