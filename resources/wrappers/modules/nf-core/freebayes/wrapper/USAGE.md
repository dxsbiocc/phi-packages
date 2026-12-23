# FreeBayes

## Modes
- Diploid germline calling (default): Supply coordinate-sorted `bam` + `.bai` and `fasta` + `.fai` (optional `target_bed`).
- Somatic / pooled / microbial calling: Pass `--pooled-continuous --min-alternate-fraction 0.05` (pooled/somatic) or `-p 1` (haploid) in `args`.

## Built-in Flags
- Runs `freebayes -f <fasta>` and outputs bgzipped `.vcf.gz`.

## Common Pitfalls
- Input BAMs MUST have `@RG` read groups and `.bai` index, and `fasta` MUST have matching `.fai` index.
- Single-threaded `freebayes` is slow on whole human genomes—supply `target_bed` regions to scatter.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::freebayes`).
- Moderate footprint (2–4 CPUs, 8–16 GB RAM).
