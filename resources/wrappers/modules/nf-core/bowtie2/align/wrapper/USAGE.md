# bowtie2 align

## Modes
- ChIP/ATAC/CUT&RUN short-read alignment: Provide `reads`, pre-built Bowtie2 `index` directory, and `fasta`.
- Local vs end-to-end: Default is `--end-to-end`; pass `--local --very-sensitive-local` in `args` for CUT&RUN/CUT&Tag or untrimmed reads.
- Paired-end insert size: Pass `-X 700` (or `-X 1000` for ATAC/CUT&Tag) and `--no-mixed --no-discordant` in `args` as needed.

## Built-in Flags
- Runs `bowtie2 -x <index> -p $task.cpus` with optional `save_unaligned=true` and `sort_bam=true`.
- Logs alignment statistics to `*.bowtie2.log` for MultiQC parsing.

## Common Pitfalls
- Default max fragment length `-X` is 500 bp; ATAC-seq and CUT&Tag often have 500–1000 bp fragments and need `-X 1000` in `args`.
- `index` must be the directory containing `*.bt2` or `*.bt2l` index files.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bowtie2` + `samtools`).
- Allocate >= 16 GB RAM for mammalian genomes.
