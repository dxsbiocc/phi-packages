# bedtools intersect

## Modes
- Overlap reporting: Pass `-wa -wb` (report both A and B entries), `-u` (unique A entries with >=1 overlap), or `-v` (A entries with NO overlap) in `args`.
- Reciprocal / stranded overlap: Pass `-f 0.5 -r` (50% reciprocal) or `-s` (same strand) in `args`.

## Built-in Flags
- Runs `bedtools intersect -a <intervals1> -b <intervals2>` with optional `chrom_sizes` (`-g`) for `-sorted` mode.

## Common Pitfalls
- Chromosome naming (`chr1` vs `1`) must match between `intervals1` and `intervals2` or intersection silently returns 0 rows.
- Using `-sorted` in `args` requires BOTH inputs sorted in the exact chromosome order of `chrom_sizes`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bedtools`).
- Fast and low-memory (1–2 CPUs, 4–8 GB RAM).
