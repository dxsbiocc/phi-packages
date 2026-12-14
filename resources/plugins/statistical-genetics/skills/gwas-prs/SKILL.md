---
name: gwas-prs
description: >-
  Evaluate polygenic risk scores (PRS) against binary or quantitative
  phenotypes (incremental R^2/Nagelkerke R^2, AUC, decile odds ratios,
  calibration, and ancestry-stratified portability).
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - StatisticalGenetics
---

# Role & Scope

Evaluate polygenic risk scores (PRS) against binary or quantitative phenotypes (incremental R^2/Nagelkerke R^2, AUC, decile odds ratios, calibration, and ancestry-stratified portability). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gwas_prs_score.py` | Compute individual-level C+T Polygenic Risk Scores from GWAS summary statistics and VCF/dosage genotypes (`prs_scores.tsv` consumable by `gwas_prs_eval.py`) | [Usage](#gwas_prs_scorepy) |
| `gwas_prs_eval.py` | Evaluate Polygenic Risk Scores (incremental R²/AUC, decile ORs, Cox HR, and calibration) with ancestry-portability caveats | [Usage](#gwas_prs_evalpy) |

---

## `gwas_prs_score.py`

### When to Use
- Compute individual-level Clumping + Thresholding (C+T) Polygenic Risk Scores from GWAS summary statistics and individual genotypes (multi-sample VCF/VCF.gz or dosage TSV/CSV), with allele/strand & palindromic harmonization, mean imputation, multi-threshold scoring, and optional phenotype merge for direct input into `gwas_prs_eval.py`.

### How to Use
```bash
python ./scripts/gwas_prs_score.py \
  --sumstats <sumstats.tsv> \
  --genotypes <cohort.vcf.gz> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and pass `prs_scores.tsv` to `gwas_prs_eval.py`.

---

## `gwas_prs_eval.py`

### When to Use
- Standardize a polygenic risk score (prs_z), compare Clinical Covariates Only vs Covariates + PRS models (delta-R2 / Nagelkerke / liability R2, LRT P, delta-AUC or Cox PH delta-C-index), and compute OR/HR risk stratification across PRS quantiles vs Middle 40-60%.

### How to Use
```bash
python ./scripts/gwas_prs_eval.py \
  --cohort <cohort> \
  --prs_col <prs_col> \
  --outcome_col <outcome_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Incremental predictive value over covariates**: Always evaluate PRS incremental `R²` (Nagelkerke/liability scale) or `ΔAUC` above age, sex, and ancestry PCs rather than raw unadjusted PRS association alone.
- **Cross-ancestry portability decay**: PRS weights derived from European GWAS lose predictive accuracy in non-European cohorts due to LD and allele-frequency differences; report ancestry-stratified metrics and portability caveats explicitly.
- **Calibration & clinical utility**: High relative odds ratios in the top PRS decile do not guarantee clinical calibration or absolute-risk reclassification; inspect calibration slopes alongside discrimination.
