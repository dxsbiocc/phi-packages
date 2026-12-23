# GATK4 Mutect2

## Modes
- **Tumor-normal somatic calling**: Pass `tumour_bam`/`tumour_bai`, `normal_bam`/`normal_bai`, `fasta`/`fai`/`dict`, plus optional `germline`/`germline_tbi` and `pon`/`pon_tbi`.
- **Tumor-only somatic calling**: Omit `normal_bam`/`normal_bai` and supply `germline` (gnomAD AF-only VCF) and `pon` (Panel of Normals) to control germline contamination.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--input`, `--normal`, `--output`, `--reference`, `--panel-of-normals`, `--germline-resource`, `--intervals`, and `--tmp-dir`.

## Common Pitfalls
- Every BAM/CRAM and VCF input must have a matching index (`.bai`/`.crai`, `.tbi`) and the reference FASTA requires both `.fai` and `.dict`.
- Raw Mutect2 VCFs are unfiltered; run `FilterMutectCalls` (or use `nf-core/workflows/sarek`) before downstream interpretation.

## Runtime
- Supports `docker`, `singularity`, and `conda`.
