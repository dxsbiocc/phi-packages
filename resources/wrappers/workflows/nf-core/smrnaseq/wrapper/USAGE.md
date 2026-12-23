# nf-core/smrnaseq

## Modes
- miRNA / small RNA quantification: Provide `input` CSV, reference `fasta`/`genome`, and `mirna_species` (3-letter miRBase code, e.g. `hsa`, `mmu`) + `mirtrace_species`.
- MirGeneDB mode: Enable `mirgenedb=true` and set `mirgenedb_species` for curated MirGeneDB annotations.

## Built-in Flags
- Runs fastp/Cutadapt 3' adapter trimming, optional UMI deduplication, Bowtie1 alignment against mature/hairpin miRNAs and reference genome, mirtop/edgeR QC, and MultiQC.
- Publishes mature/hairpin miRNA count matrices and miRTrace QC in `outdir`.

## Common Pitfalls
- Small RNA libraries MUST have the correct 3' adapter sequence (`protocol`: `illumina`, `nextflex`, `qiaseq`, `cats`, or custom `--three_prime_adapter`), otherwise reads won't align.
- `mirna_species` and `mirtrace_species` must be valid 3-letter codes (`hsa`, `mmu`, `rno`, etc.).
- Do not use long-read or standard mRNA aligners; short 18–25 nt miRNA reads require Bowtie1.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Lightweight footprint (8 CPUs, 16 GB RAM).
