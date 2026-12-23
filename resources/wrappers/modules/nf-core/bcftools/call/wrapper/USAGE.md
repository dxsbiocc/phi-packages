# bcftools call

## Modes
- Multiallelic caller (recommended): Pass `-m -v` in `args` (multiallelic-caller, variant sites only).
- Consensus caller: Pass `-c -v` in `args` for legacy consensus calling.
- Ploidy control: Pass `--ploidy GRCh38` or `--ploidy 1` (haploid/viral/bacterial) in `args`.

## Built-in Flags
- Runs `bcftools call --threads $task.cpus` on mpileup VCF/BCF input and writes compressed VCF/BCF.

## Common Pitfalls
- Must include either `-m` or `-c` in `args`; `bcftools call` errors out if neither calling model is specified.
- Forgetting `--ploidy 1` on haploid/viral/mitochondrial genomes produces spurious heterozygous calls.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bcftools`).
- Lightweight (2–4 CPUs, 4–8 GB RAM).
