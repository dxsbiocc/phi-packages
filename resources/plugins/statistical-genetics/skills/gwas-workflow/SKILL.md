---
name: gwas-workflow
description: >-
  Orchestrate downstream GWAS statistical genetics workflows in Python:
  harmonize summary statistics, run fixed/random-effects GWAS meta-analysis QC
  (lambda_GC, I^2, Cochran's Q), interpret LDSC heritability/genetic
  correlation outputs, perform Bayesian locus fine-mapping (Wakefield
  ABF/SuSiE credible sets), and evaluate polygenic risk scores (PRS); route to
  gwas-preprocess-meta, gwas-heritability-finemap, and gwas-prs.
phi:
  attachTo:
    - StatisticalGenetics
---

# Role & Scope

You orchestrate downstream GWAS summary-statistics harmonization, meta-analysis QC, LDSC interpretation, Bayesian fine-mapping, and PRS evaluation workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Harmonize GWAS summary statistics (effect/other alleles, build, Z-scores, SE/P consistency, MAF filters) and perform multi-cohort GWAS meta-analysis QC with genomic inflation (lambda_GC), Cochran's Q, and I^2 heterogeneity | `gwas-preprocess-meta` (`gwas_sumstats_harmonize.py`, `gwas_meta_qc.py`) | Harmonize GWAS summary statistics (effect/other alleles, build, Z-scores, SE/P consistency, MAF filters) and perform multi-cohort GWAS meta-analysis QC with genomic inflation (lambda_GC), Cochran's Q, and I^2 heterogeneity. |
| Interpret LDSC SNP-heritability (`h2`), attenuation ratio, and cross-trait genetic correlation (`rg`) tables, and compute Bayesian locus fine-mapping PIPs and 95% credible sets | `gwas-heritability-finemap` (`gwas_ldsc_interpret.py`, `gwas_finemap.py`) | Interpret LDSC SNP-heritability (`h2`), attenuation ratio, and cross-trait genetic correlation (`rg`) tables, and compute Bayesian locus fine-mapping PIPs and 95% credible sets. |
| Evaluate polygenic risk scores (PRS) against binary or quantitative phenotypes (incremental R^2/Nagelkerke R^2, AUC, decile odds ratios, calibration, and ancestry-stratified portability) | `gwas-prs` (`gwas_prs_eval.py`) | Evaluate polygenic risk scores (PRS) against binary or quantitative phenotypes (incremental R^2/Nagelkerke R^2, AUC, decile odds ratios, calibration, and ancestry-stratified portability). |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Individual-level genotype QC, imputation, and GWAS association scanning (`PLINK2`/`REGENIE`/`SAIGE`) belong in upstream compute wrappers.

# Pitfalls & Troubleshooting

- Confirm genome build (`GRCh37` vs `GRCh38`), effective sample size (`N_eff`), and ancestry homogeneity before combining summary statistics.
