# Trim Galore!

## Modes
- Standard Illumina trimming: Supply SE or PE `reads`; auto-detects Illumina/Nextera/Small-RNA adapters.
- RRBS / Bisulfite mode: Pass `--rrbs` (or `--clip_R1` / `--clip_R2` for WGBS/EM-seq) in `args`.
- FastQC after trimming: Pass `--fastqc` in `args` to emit post-trim FastQC reports.

## Built-in Flags
- Wraps Cutadapt via `trim_galore` with automatic paired-end (`--paired`) detection and gzipped output.
- Emits `*_trimming_report.txt` for MultiQC.

## Common Pitfalls
- Do not set `--cores` > 8 in `args`; Trim Galore recommends 4–8 cores (each core spawns Cutadapt + pigz).
- For non-standard 3' adapters (e.g. custom small-RNA), pass `-a <SEQ>` explicitly in `args`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::trim-galore`).
- Moderate footprint (4–8 CPUs, 8 GB RAM).
