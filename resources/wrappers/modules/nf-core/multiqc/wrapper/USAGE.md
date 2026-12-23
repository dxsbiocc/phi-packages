# MultiQC

## Modes
- Aggregate QC report: Pass a directory or list of QC log files in `multiqc_files` plus optional `multiqc_config` YAML.
- Custom branding/filtering: Pass `--title` or `--ignore` flags via `args`.

## Built-in Flags
- Runs `multiqc --force` and emits `multiqc_report.html`, `multiqc_data/`, and `multiqc_plots/`.

## Common Pitfalls
- Passing an empty directory or unsupported raw files (e.g. only BAMs without tool logs) produces an empty report or exit failure.
- Duplicate sample filenames across sub-runs overwrite each other unless `--dirs` (`-d`) is passed in `args`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::multiqc`).
- Lightweight (2 CPUs, 4–8 GB RAM).
