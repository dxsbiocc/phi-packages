# nf-core/airrflow

## Modes
- Bulk BCR/TCR (`mode='fastq'`): Set `library_generation_method` (e.g. `specific_pcr_umi`, `rt_oligo_dT_umi`, `dt_5p_race_umi`) plus `cprimers`/`vprimers` or `race_linker`.
- Assembled repertoire (`mode='assembled'`): Start from pre-assembled AIRR TSV/FASTA files (e.g. 10x Cell Ranger VDJ output).

## Built-in Flags
- Runs pRESTO QC/UMI consensus, IgBLAST V(D)J annotation, Change-O clonal clustering, Dowser lineage trees, and EnchantR HTML reports.
- Generates AIRR-compliant rearrangement TSVs and repertoire QC summaries in `outdir`.

## Common Pitfalls
- Mismatched `umi_length`, `umi_position`, or `umi_start` causes pRESTO to discard >90% of reads at primer/UMI extraction.
- Provide IMGT reference databases or allow the pipeline to download them on a host with internet access (pre-stage on offline HPC).
- For 10x single-cell VDJ FASTQs, Cell Ranger steps require Docker/Singularity; starting from `mode='assembled'` works 100% under Conda.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (61/63 processes Conda-capable; optional 10x `cellranger` requires container).
- Allocate >= 16 GB RAM for IgBLAST and clonal threshold estimation on large cohorts.
