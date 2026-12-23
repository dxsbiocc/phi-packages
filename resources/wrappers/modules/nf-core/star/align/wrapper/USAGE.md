# STAR align

## Modes
- **Standard RNA-seq alignment**: Pass `index` (STAR genome directory), `reads` (FASTQ file(s)), and `outdir` (plus optional `gtf` for splice-junction annotation).
- **Transcriptome / fusion-ready alignment**: Use the full `nf-core/workflows/rnaseq` or `nf-core/workflows/rnafusion` workflow when you need Salmon/RSEM quantification or Arriba/STAR-Fusion outputs.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--genomeDir`, `--readFilesIn`, `--runThreadN`, `--outFileNamePrefix`, `--outSAMtype`, and `--sjdbGTFfile` (when `gtf` is provided).

## Common Pitfalls
- The STAR `index` must be built with a compatible STAR major version; version mismatch causes immediate exit on genome load.
- Human/mouse genome indices require at least 32–40 GB RAM; insufficient memory causes SIGKILL (exit 137).

## Runtime
- Supports `docker`, `singularity`, and `conda`.
- High-memory process: allocate >= 32 GB RAM for mammalian genomes.
