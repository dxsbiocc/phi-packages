# kallisto quant

## Modes
- Paired-end pseudo-alignment (default): Supply PE `reads` + Kallisto `index`.
- Single-end mode: MUST provide `fragment_length` (`-l`) and `fragment_length_sd` (`-s`) because Kallisto cannot estimate fragment distribution from SE reads.
- Bootstrap uncertainty (for Sleuth): Pass `-b 100` in `args`.

## Built-in Flags
- Runs `kallisto quant -t $task.cpus` and writes `abundance.tsv`, `abundance.h5`, and `run_info.json`.
- Supports `--rf-stranded` or `--fr-stranded` via `args`.

## Common Pitfalls
- Running single-end reads without `fragment_length` and `fragment_length_sd` fails immediately.
- Kallisto index version must match the Kallisto binary version (v0.46 vs v0.50+ index formats differ).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::kallisto`).
- Very fast and lightweight (4–8 CPUs, 8 GB RAM).
