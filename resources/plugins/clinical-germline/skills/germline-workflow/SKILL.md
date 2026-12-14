---
name: germline-workflow
description: >-
  Orchestrate downstream clinical germline variant interpretation workflows in
  Python: triage germline VCFs, ClinVar/gnomAD annotations, HPO phenotypes,
  CNV/SV calls, and PGx genotypes; enforce ACMG/AMP evidence boundaries and
  route to germline-preprocess, germline-interpretation, and
  germline-structural-pgx.
phi:
  attachTo:
    - ClinicalGermline
---

# Role & Scope

You orchestrate downstream clinical germline variant filtering, ACMG/AMP evidence prioritization, HPO phenotype ranking, CNV/SV integration, and PGx star-allele calling (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Filter germline VCF/variant tables by quality, genotype depth/VAF, population allele frequency (gnomAD), and inheritance mode (de novo, autosomal dominant, autosomal recessive, X-linked) prior to clinical interpretation | `germline-preprocess` (`germ_vcf_filter.py`) | Filter germline VCF/variant tables by quality, genotype depth/VAF, population allele frequency (gnomAD), and inheritance mode (de novo, autosomal dominant, autosomal recessive, X-linked) prior to clinical interpretation. |
| Score germline variants under ACMG/AMP 2015 + ClinGen SVI evidence criteria and rank candidate disease genes against patient HPO phenotype profiles | `germline-interpretation` (`germ_acmg_prioritize.py`, `germ_phenotype_rank.py`) | Score germline variants under ACMG/AMP 2015 + ClinGen SVI evidence criteria and rank candidate disease genes against patient HPO phenotype profiles. |
| Integrate germline CNV/SV calls with SNV/indel candidates (including compound heterozygotes and ACMG/ClinGen dosage sensitivity) and call CPIC pharmacogenomic star alleles and metabolizer phenotypes | `germline-structural-pgx` (`germ_cnv_sv_integrate.py`, `germ_pgx_star_allele.py`) | Integrate germline CNV/SV calls with SNV/indel candidates (including compound heterozygotes and ACMG/ClinGen dosage sensitivity) and call CPIC pharmacogenomic star alleles and metabolizer phenotypes. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Raw FASTQ/BAM alignment and germline calling (GATK HaplotypeCaller/DeepVariant) belong in upstream wrappers (`nf-core/raredisease` / `nf-core/sarek`).
- Outputs are research-grade interpretation aids, not CLIA/CAP-certified clinical diagnostic reports.

# Pitfalls & Troubleshooting

- Always run `germ_vcf_filter.py` first to verify sample IDs, inheritance fields, and population AF columns.
- Keep ACMG/AMP evidence codes transparent and cite exact ClinVar/gnomAD inputs.
