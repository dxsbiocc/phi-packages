# deeptools bamCoverage

## Modes
- Normalized bigWig track generation: Supply coordinate-sorted `bam` + `.bai` and pass `--normalizeUsing CPM` (or `RPKM`, `BPM`, `RPGC`) in `args`.
- RPGC / ATAC / ChIP tuning: Combine `--normalizeUsing RPGC --effectiveGenomeSize 2913022398 --binSize 10 --extendReads` in `args`.

## Built-in Flags
- Runs `bamCoverage -p $task.cpus` and outputs `.bigWig` (or `.bedGraph` if `-of bedgraph` is set in `args`).

## Common Pitfalls
- `--normalizeUsing RPGC` fails unless `--effectiveGenomeSize` is also passed in `args`.
- `--extendReads` without an explicit fragment length only works on paired-end BAMs; for single-end ChIP-seq pass `--extendReads 200`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::deeptools`).
- Lightweight to moderate (4–8 CPUs, 8–16 GB RAM).
