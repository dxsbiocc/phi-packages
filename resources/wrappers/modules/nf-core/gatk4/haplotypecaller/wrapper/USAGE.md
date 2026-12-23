# GATK4 HaplotypeCaller

## Modes
- **Single-sample germline VCF**: Pass `bam`, `bai`, `fasta`, `fai`, `dict`, and `outdir`.
- **GVCF mode (for joint genotyping)**: Use `nf-core/workflows/sarek` or `nf-core/workflows/raredisease` for cohort-level `-ERC GVCF` + GenomicsDBImport + GenotypeGVCFs.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--input`, `--output`, `--reference`, `--native-pair-hmm-threads`, `--dbsnp`, `--intervals`, and `--tmp-dir`.

## Common Pitfalls
- Missing `.fai` or `.dict` alongside `fasta` causes immediate GATK startup failure.
- Ensure BAM read groups (`@RG` with `SM` tag) are present before calling HaplotypeCaller.

## Runtime
- Supports `docker`, `singularity`, and `conda`.
