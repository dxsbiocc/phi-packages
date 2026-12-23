# nf-core/ampliseq

## Modes
- 16S/18S/ITS amplicon ASV workflow: Provide `input` samplesheet (or directory) with `FW_primer` and `RV_primer` for Cutadapt -> DADA2 -> QIIME2.
- Taxonomy assignment: Select `dada_ref_taxonomy` (e.g. `silva`, `gtdb`, `unite`) and/or `qiime_ref_taxonomy`.
- Contaminant removal: Enable `decontam=true` when negative control samples are annotated in metadata.

## Built-in Flags
- Runs FastQC, Cutadapt primer trimming, DADA2 denoising/chimera removal, taxonomic classification, and QIIME2 diversity/barplots.
- Outputs ASV count tables, representative sequences, taxonomy tables, and MultiQC report in `outdir`.

## Common Pitfalls
- Omitting or reversing `FW_primer`/`RV_primer` leaves primers untrimmed and causes DADA2 error-rate learning or read merging to fail.
- Over-aggressive truncation (`trunc_qmin`, `trunclenf`, `trunclenr`) removes the overlap needed to merge paired-end reads.
- Reference taxonomy downloads require network access unless local taxonomy archives are supplied.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 16 GB RAM for SILVA/GTDB taxonomy classification.
