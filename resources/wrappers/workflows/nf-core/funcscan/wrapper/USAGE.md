# nf-core/funcscan

## Modes
- Modular functional screening: Enable any combination of `run_arg_screening` (AMR), `run_amp_screening` (antimicrobial peptides), `run_bgc_screening` (biosynthetic gene clusters), and `run_cazyme_screening`.
- Annotation engine: Choose `annotation_tool` (`prodigal`, `prokka`, `bakta`, or `pyrodigal`).

## Built-in Flags
- Runs ORF prediction/annotation followed by harmonized multi-tool screening (AMRFinderPlus/RGI/DeepARG, antiSMASH/GECCO, Macrel/AMPir, dbCAN) and hAMRonization.
- Publishes unified screening summaries and optional genome annotations (`save_annotations=true`) in `outdir`.

## Common Pitfalls
- Input `input` CSV must point to assembled contigs/MAGs (FASTA), not raw FASTQ reads.
- Each screening track requires its own reference database (e.g. `cazyme_dbcan_db`, Bakta DB, antiSMASH DB); pre-stage databases on offline clusters.
- Turning on all 4 tracks simultaneously on hundreds of MAGs increases runtime and memory substantially.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM when running antiSMASH or Bakta.
