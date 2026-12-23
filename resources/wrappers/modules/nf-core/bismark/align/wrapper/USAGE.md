# Bismark align

## Modes
- Directional WGBS/RRBS (default): Supply trimmed `reads` and pre-built Bismark `index` directory.
- Non-directional / PBAT libraries: Pass `--non_directional` or `--pbat` in `args`.

## Built-in Flags
- Runs `bismark` (Bowtie2 backend by default) and emits bisulfite-aligned BAM and alignment report.

## Common Pitfalls
- Passing `--parallel N` in `args` multiplies CPU and RAM usage by ~3–4x per parallel thread (each spawns 2–4 Bowtie2 instances); keep `--parallel` modest.
- `index` must contain the `Bisulfite_Genome/` subdirectory created by `bismark/genomepreparation`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bismark`).
- Allocate >= 32 GB RAM for mammalian genomes.
