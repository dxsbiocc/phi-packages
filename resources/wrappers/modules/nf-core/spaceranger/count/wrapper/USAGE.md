# spaceranger count

## Modes
- Visium FFPE / CytAssist (probe-based): Supply `reads`, `reference`, `image`, `slide`/`area` (or `loupe_alignment`), AND `probeset` CSV.
- Visium Fresh Frozen (poly-A): Supply `reads`, `reference`, `image`, and `slide`/`area` (omit `probeset`).

## Built-in Flags
- Runs `spaceranger count --localcores=$task.cpus --localmem=<GB>` and emits `outs/` (spatial coordinates, filtered/raw feature-barcode matrices, `web_summary.html`, `cloupe.cloupe`).

## Common Pitfalls
- Visium FFPE/CytAssist runs fail unless `probeset` matches the exact human/mouse probe set version.
- Proprietary 10x Genomics binary: requires `singularity` or `docker` profile (no Conda package).
- Set `--create-bam=true` or `false` in `args` for Space Ranger v3+ (required explicitly in v3+).

## Runtime
- Requires `singularity` or `docker` profile (proprietary 10x Genomics tool).
- Allocate >= 16 CPUs and 64 GB RAM.
