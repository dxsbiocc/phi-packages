# macs3 callpeak

## Modes
- **Narrow peaks (TF ChIP-seq / ATAC-seq)**: Pass `ipbam` + `macs3_gsize` (e.g., `hs`, `mm`, or numeric genome size) + optional `controlbam`. Set `args` such as `--qvalue 0.01 --keep-dup all` (for ATAC-seq, add `--nomodel --shift -100 --extsize 200`).
- **Broad histone marks (H3K27me3, H3K36me3, H3K9me3)**: Pass `ipbam` + `controlbam` + `macs3_gsize` and set `args: "--broad --broad-cutoff 0.1"`.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--gsize`, `--format`, `--name`, `--treatment`, and `--control` (when `controlbam` is provided).

## Common Pitfalls
- Passing `-f`/`--format` or `-g`/`--gsize` inside `args` conflicts with the built-in flags from `main.nf`.
- Paired-end BAMs require `BAMPE` format when fragment lengths should be used directly; verify whether the BAM is single-end or paired-end before setting `--shift`/`--extsize`.

## Runtime
- Supports `docker`, `singularity`, and `conda`.
