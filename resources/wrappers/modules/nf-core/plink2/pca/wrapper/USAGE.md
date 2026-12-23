# plink2 pca

## Modes
- Exact PCA (small/medium cohorts): Pass `--pca 10` (or desired PC count) in `args` with `.pgen/.pvar/.psam` or `.bed/.bim/.fam`.
- Approximate PCA (large biobanks, >5,000 samples): Pass `--pca 20 approx` in `args`.

## Built-in Flags
- Runs `plink2 --threads $task.cpus` and emits `*.eigenvec` and `*.eigenval`.

## Common Pitfalls
- LD-prune and MAF-filter (`--maf 0.01`) genotypes before PCA, or top PCs will capture high-LD inversion regions rather than ancestry.
- Provide `--allow-extra-chr` in `args` for non-human organisms or contigs outside 1–26.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::plink2`).
- Allocate >= 16–32 GB RAM for biobank-scale matrices.
