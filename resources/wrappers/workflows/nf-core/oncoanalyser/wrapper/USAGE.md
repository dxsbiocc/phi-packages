# nf-core/oncoanalyser

## Modes
- WGS tumor/normal (`mode='wgts'`): Full Hartwig WiGiTS somatic SNV/indel (SAGE), SV (GRIDSS/ESPRESSO), CNV/purity (PURPLE), and clinical reporting (ORANGE).
- Targeted panel (`mode='targeted'`): Requires `panel` preset matching the capture panel.
- WTS RNA-only or paired DNA+RNA: Include WTS rows in `input` CSV for Isofox expression/fusion calling.

## Built-in Flags
- Executes complete Hartwig clinical oncology suite with matched reference data staging and integrated HTML/PDF clinical reports.
- Supports `genome_version` (`37` or `38`) and `sequencing_platform` configuration.

## Common Pitfalls
- Requires Hartwig reference data bundle (`ref_data_hmf_data_path`) matching `genome_version`; cannot run without it.
- Ensure `sample_type` (`tumor` vs `normal`) and `filetype` (`fastq`, `bam`, `cram`) in `input` CSV strictly follow oncoanalyser schema.
- WGS runs are compute-intensive; use HPC scheduler with >= 64 GB RAM nodes.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable, 53/53 processes).
- Allocate >= 64 GB RAM and 16+ CPUs for WGS tumor/normal pairs.
