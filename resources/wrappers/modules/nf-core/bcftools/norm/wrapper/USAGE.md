# bcftools norm

## Modes
- Left-align & split multiallelics: Pass `-m -any -f <fasta>` (wrapper supplies `-f` via `fasta` input) in `args` to decompose multiallelic sites before annotation.
- Reference check mode: Pass `-c s` (fix ref mismatches) or `-c w` (warn) or `-c e` (error, default) in `args`.

## Built-in Flags
- Runs `bcftools norm --fasta-ref <fasta> --threads $task.cpus` and writes normalized `.vcf.gz`/`.bcf`.

## Common Pitfalls
- Default `-c e` aborts on the first REF allele mismatch if the VCF was called against a slightly different genome build.
- Always normalize (`-m -any`) before intersecting VCFs or annotating with VEP/ClinVar/gnomAD.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bcftools`).
- Lightweight (2–4 CPUs, 4–8 GB RAM).
