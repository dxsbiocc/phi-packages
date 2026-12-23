# nf-core/mag

## Modes
- De novo shotgun metagenomics: Provide `input` CSV of short/long reads for QC -> host removal (`host_fasta`/`host_genome`) -> assembly (MEGAHIT/SPAdes) -> binning (MetaBAT2/MaxBin2/CONCOCT/MetaBinner/SemiBin) -> CheckM/GTDB-Tk.
- Pre-assembled binning: Provide `assembly_input` CSV to skip assembly and start directly at binning/QC.
- Single-end mode: Set `single_end=true` for single-end short-read libraries.

## Built-in Flags
- Performs adapter/quality trimming, optional `bbnorm` normalization, multi-binner MAG recovery, DAS Tool refinement, and QUAST/CheckM/Busco QC.
- Publishes refined MAG FASTAs, assembly/binning QC tables, and MultiQC report in `outdir`.

## Common Pitfalls
- Co-assembly across large cohorts consumes huge RAM (>128 GB); use per-sample assembly (`coassemble_group` unset) unless necessary.
- GTDB-Tk and Kraken2/CAT databases are tens of GB—pre-stage them locally or disable those optional steps on resource-limited hosts.
- Set `host_fasta` for clinical/gut samples to remove human/host contamination before assembly.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 64 GB RAM for SPAdes/GTDB-Tk on complex metagenomes.
