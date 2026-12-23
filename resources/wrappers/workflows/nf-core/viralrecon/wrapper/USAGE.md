# nf-core/viralrecon

## Modes
- Amplicon viral sequencing (`protocol='amplicon'`): Provide `input` CSV, `platform` (`illumina` or `nanopore`), viral `fasta`/`gff`, and `primer_bed` (or `primer_set` + `primer_set_version`).
- Metagenomic/shotgun viral (`protocol='metagenomic'`): Skips primer trimming and performs de novo assembly + reference mapping.

## Built-in Flags
- Runs adapter/primer trimming (iVar/ARTIC), Bowtie2/minimap2 alignment, variant calling (iVar/BCFtools/Medaka), consensus FASTA generation, Nextclade/Pangolin lineage QC, and MultiQC.
- Publishes consensus genomes, annotated VCFs, depth plots, and lineage summaries in `outdir`.

## Common Pitfalls
- In `protocol='amplicon'`, omitting `primer_bed` (or mismatched `primer_set` version) leaves primer sequences in alignments and introduces false-positive variants.
- `platform='nanopore'` requires `fastq_dir` / ARTIC-compatible inputs rather than paired Illumina `fastq_1`/`fastq_2`.
- Ensure `fasta` reference matches the virus strain (e.g. SARS-CoV-2 MN908947.3) expected by your primer scheme.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Lightweight footprint (4–8 CPUs, 8–16 GB RAM).
