# nf-core/sarek

## Modes
- Germline or somatic WGS/WES from FASTQ (`step='mapping'`, default): Provide `input` CSV (`patient,sex,status,sample,lane,fastq_1,fastq_2`) with `status=0` (normal) and `status=1` (tumor).
- Resume from BAM/CRAM (`step='markduplicates'`, `'prepare_recalibration'`, `'variant_calling'`, or `'annotate'`): Skip upstream alignment.
- Caller selection: Pass `--tools` (e.g. `haplotypecaller`, `mutect2`, `strelka`, `manta`, `cnvkit`, `vep`, `snpeff`).

## Built-in Flags
- Runs BWA-MEM/BWA-MEM2/DragMap alignment, duplicate marking, BQSR, multi-caller germline/somatic SNV/indel/SV/CNV calling, and VEP/SnpEff annotation.
- Outputs CRAM/BAMs, annotated VCFs, and comprehensive MultiQC report in `outdir`.

## Common Pitfalls
- In `input` CSV, `status` must be `0` for normal and `1` for tumor; paired somatic calling requires both rows to share the same `patient` ID.
- Provide `--intervals` BED for WES/panel runs or whole-genome scatter intervals will waste hours on off-target regions.
- Specify `--no_intervals` only for small genomes/tests; BQSR requires known-sites VCFs (`dbsnp`, `known_indels`) unless `--skip_tools baserecalibrator` is set.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable for open-source callers).
- Allocate >= 32–64 GB RAM for human WGS alignment and Mutect2/HaplotypeCaller.
