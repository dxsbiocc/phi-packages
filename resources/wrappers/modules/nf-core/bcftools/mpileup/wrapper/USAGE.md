# bcftools mpileup + call

## Modes
- Germline/population variant calling: Supply coordinate-sorted `bam`, `fasta`, and optional `intervals` BED; module pipes `bcftools mpileup | bcftools call`.
- Annotations via `args`: Pass `-a FORMAT/AD,FORMAT/DP,INFO/AD` to emit allele depth tags for downstream filtering.

## Built-in Flags
- Runs `bcftools mpileup` followed by `bcftools call` (`ext.args2`) and `bcftools stats`, outputting bgzipped `.vcf.gz` + `.tbi`.
- Automatically indexes output VCF when `save_mpileup` / tabix indexing is active.

## Common Pitfalls
- BAM and FASTA chromosome names must match exactly (`chr1` vs `1`) or pileup emits 0 variants.
- Set `--max-depth` in `args` for deep amplicon/targeted sequencing (default caps at 250 reads per site).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bcftools`).
- Low memory (4–8 GB RAM); parallelize by chromosome/intervals for WGS.
