# bcftools filter

## Modes
- Hard-filter (remove records): Pass `-i 'QUAL>=30 && DP>=10'` (include) or `-e 'QUAL<30 || DP<10'` (exclude) in `args`.
- Soft-filter (tag FILTER column): Combine `-s LowQual -m +` with `-e '...'` in `args` to retain records with filter tags.

## Built-in Flags
- Runs `bcftools filter --threads $task.cpus` and outputs filtered VCF/BCF (compressed if `-O z` is set).

## Common Pitfalls
- Do not mix `-i` and `-e` in the same `bcftools filter` call (mutually exclusive).
- Quote filter expressions carefully inside `args` so shell metacharacters (`&&`, `||`, `<`, `>`) are preserved.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bcftools`).
- Lightweight (2–4 CPUs, 4 GB RAM).
