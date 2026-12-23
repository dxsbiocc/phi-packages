# nf-core/hic

## Modes
- HiC-Pro / Pairtools processing: Provide `input` CSV, `fasta` (or `genome`), and either enzyme `digestion` (e.g. `mboi`, `dpnii`, `hindiii`) or custom `restriction_site`.
- Micro-C / DNase Hi-C: Set `dnase=true` when no restriction enzyme was used.

## Built-in Flags
- Performs Bowtie2/BWA alignment, valid-pair filtering, deduplication, multi-resolution `.cool`/`.mcool` matrix generation, ICE balancing, TAD/compartment calling, and MultiQC.
- Outputs contact matrices, valid pairs, and distance-decay QC in `outdir`.

## Common Pitfalls
- Wrong `digestion` enzyme causes ligation-junction trimming and fragment assignment to drop most valid pairs.
- Provide pre-built `bwt2_index` or `bwa_index` for mammalian genomes to save hours of index construction.
- High-resolution (1–5 kb) human Hi-C matrices require large scratch disk (`work/`) and >= 64 GB RAM.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (52/53 processes Conda-capable).
- Allocate >= 32–64 GB RAM and ample `work/` disk space for deep Hi-C libraries.
