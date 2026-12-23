# cellranger multi

## Modes
- Multiplexed / multi-modal 10x (Flex, CMO/CellPlex, GEX + VDJ + Feature Barcode): Supply a `multi` config CSV defining `[gene-expression]`, `[vdj]`, `[feature]`, `[libraries]`, and `[samples]` sections.

## Built-in Flags
- Runs `cellranger multi --id=<sample> --csv=<config> --localcores=$task.cpus --localmem=<GB>`.
- Publishes `outs/per_sample_outs/` and `outs/multi/` into `outdir`.

## Common Pitfalls
- Paths inside the `multi` CSV (`reference`, `fastqs`, `probe-set`) must resolve inside the container (use staged relative paths or mounted absolute paths).
- Proprietary 10x Genomics binary: requires `singularity` or `docker` profile (no Conda package).
- Cell Ranger v8+ requires explicit `create-bam,true` or `create-bam,false` under `[gene-expression]`.

## Runtime
- Requires `singularity` or `docker` profile (proprietary 10x Genomics tool).
- Allocate >= 16 CPUs and 64 GB RAM.
