# Kraken2

## Modes
- Shotgun taxonomic classification: Supply SE/PE FASTQ `reads` and a pre-built Kraken2 `db` directory.
- Confidence filtering: Pass `--confidence 0.1` (or `0.05`–`0.2`) in `args` to reduce false-positive species assignments.
- Save classified/unclassified reads: Enable `save_output_fastqs=true` or `save_reads_assignment=true`.

## Built-in Flags
- Runs `kraken2 --db <db> --threads $task.cpus --report <prefix>.kraken2.report.txt` with automatic `--paired` handling.

## Common Pitfalls
- Host RAM MUST exceed the `hash.k2d` database size (e.g. Standard DB needs ~70 GB RAM); use `--memory-mapping` in `args` only on fast SSDs if RAM is tight.
- `db` must be a directory containing `hash.k2d`, `opts.k2d`, and `taxo.k2d`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::kraken2`).
- Memory is dictated by `db` size (8 GB for MiniKraken, 64–128 GB for Standard/PlusPF).
