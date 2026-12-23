# plink2 score

## Modes
- Polygenic Risk Score (PRS) calculation: Supply genotype files (`.pgen`/`.bed`) and a `score` weight table (variant ID, effect allele, weight).
- Multi-score / headered tables: Pass `header cols=+scoresums` or column indices (e.g. `1 2 3 header`) in `args` to match your weight file.

## Built-in Flags
- Runs `plink2 --score ... --threads $task.cpus` and emits `*.sscore` per-sample PRS tables.

## Common Pitfalls
- Variant IDs in the weight file MUST match the ID format in `.pvar`/`.bim` (e.g. rsID vs `chr:pos:ref:alt`), otherwise 0 variants are scored.
- Effect-allele mismatches or strand flips silently invert PRS; harmonize alleles before scoring.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::plink2`).
- Fast; 4–8 CPUs and 8–16 GB RAM suffice for most cohorts.
