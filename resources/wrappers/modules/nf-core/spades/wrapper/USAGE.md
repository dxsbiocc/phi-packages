# spades

## Modes
- Isolate genome assembly (default): Supply PE/SE `illumina` reads (optional `pacbio`/`nanopore` for hybrid).
- Specialized modes via `args`: Pass `--meta` (metagenome), `--rna` (transcriptome), `--sc` (single-cell MDA), or `--isolate` (high-coverage bacterial isolate).

## Built-in Flags
- Runs `spades.py --threads $task.cpus --memory $maxmem` and emits scaffolds, contigs, assembly graph (`.gfa.gz`), and logs.

## Common Pitfalls
- `--meta` requires paired-end Illumina reads and cannot be combined with `--sc` or `--isolate`.
- metaSPAdes consumes heavy RAM (>64–128 GB on complex samples); switch to `megahit` if memory-constrained.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::spades`).
- Allocate >= 16 GB RAM for bacterial isolates, >= 64–128 GB for `--meta`.
