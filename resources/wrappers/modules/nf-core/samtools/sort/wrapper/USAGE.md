# samtools sort

## Modes
- Coordinate sort (default): Produces coordinate-sorted BAM/CRAM ready for indexing and variant/peak calling.
- Queryname sort: Pass `-n` in `args` when downstream tools (e.g. `bedtools bamtobed -bedpe`, `samtools fixmate`, `featureCounts`) require name-sorted reads.

## Built-in Flags
- Runs `samtools sort -@ $task.cpus` and outputs sorted BAM/CRAM (and optional index via `args` `--write-index`).
- Uses task memory ceiling to bound per-thread sort buffers.

## Common Pitfalls
- Passing aggressive `-m` (per-thread memory) in `args` multiplies by `$task.cpus` and easily triggers OOM (exit 137).
- Do not coordinate-sort before `samtools fixmate`; run `samtools sort -n` first.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::samtools`).
- Allocate >= 8–16 GB RAM and local scratch space for large WGS BAMs.
