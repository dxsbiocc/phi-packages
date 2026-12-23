# fastp

## Modes
- Auto adapter & quality trimming (default): Supply SE or PE `reads`; fastp auto-detects Illumina adapters for paired-end reads.
- UMI extraction: Pass `--umi --umi_loc=read1 --umi_len=8` in `args` for UMI-barcoded libraries.
- Read merging (`save_merged=true`): Pass `--merge` in `args` for overlapping amplicon/ancient DNA pairs.

## Built-in Flags
- Runs `fastp --thread $task.cpus` and outputs trimmed FASTQs, JSON/HTML QC reports, and optional failed/merged reads.
- Compatible with MultiQC via emitted `*.fastp.json`.

## Common Pitfalls
- For NextSeq/NovaSeq two-color chemistry, pass `--trim_poly_g` (enabled by default for NextSeq/NovaSeq) or poly-G tails remain.
- Do not use `--dedup` for amplicon or RNA-seq libraries where biological duplicates are expected.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::fastp`).
- Fast multi-threaded QC (4–8 CPUs, 4–8 GB RAM).
