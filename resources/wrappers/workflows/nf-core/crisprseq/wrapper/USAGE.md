# nf-core/crisprseq

## Modes
- Pooled screen (`analysis='screening'`): Provide FASTQ `input` + sgRNA `library` (or pre-computed `count_table`) and `contrasts` for MAGeCK/BAGEL2/DrugZ.
- Targeted editing (`analysis='targeted'`): Provide `input`, `reference_fasta`, and `protospacer` for CRISPResso2/alignment indel quantification.

## Built-in Flags
- Auto-routes between screening (count + MAGeCK RRA/MLE, BAGEL2, DrugZ) and targeted editing QC workflows based on `analysis`.
- Publishes hit tables, QC plots, and MultiQC summary in `outdir`.

## Common Pitfalls
- In screening mode, `library` sgRNA sequences must match the orientation and length of trimmed reads (check 5' stagger/trimming).
- In `contrasts` CSV, condition names must exactly match the `condition` column in `input`.
- BAGEL2 requires essential/non-essential reference gene lists matching your species gene symbol format.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Typical pooled screens finish in minutes with 8 CPUs / 16 GB RAM.
