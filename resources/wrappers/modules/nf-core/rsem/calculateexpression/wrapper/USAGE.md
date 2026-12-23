# rsem calculateexpression

## Modes
- STAR-aligned RSEM quantification: Supply FASTQ `reads` + pre-built RSEM/STAR `index` directory.
- Strandedness: Pass `--strandedness reverse` (TruSeq), `forward`, or `none` in `args`.

## Built-in Flags
- Runs `rsem-calculate-expression --num-threads $task.cpus` and emits `*.genes.results`, `*.isoforms.results`, and BAMs.

## Common Pitfalls
- RSEM `index` must be prepared with `rsem/preparereference` using the exact same aligner (`--star` or `--bowtie2`) requested in `args`.
- Pass `--paired-end` automatically handled by wrapper for PE inputs; do not duplicate `--paired-end` in `args`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::rsem` + `star`).
- Allocate >= 32 GB RAM when using `--star` on mammalian transcriptomes.
