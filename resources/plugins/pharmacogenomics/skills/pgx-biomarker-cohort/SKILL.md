---
name: pgx-biomarker-cohort
description: >-
  Identify genomic/expression drug-sensitivity biomarkers with BH-FDR and
  tissue covariate adjustment, and train/evaluate cross-validated
  ridge/elastic-net cohort drug-response predictors.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Pharmacogenomics
---

# Role & Scope

Identify genomic/expression drug-sensitivity biomarkers with BH-FDR and tissue covariate adjustment, and train/evaluate cross-validated ridge/elastic-net cohort drug-response predictors. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `pgx_biomarker.py` | Screen genomic/expression drug-sensitivity biomarkers (MAF or continuous features) with BH FDR and effect-size ranking | [Usage](#pgx_biomarkerpy) |
| `pgx_predict_cohort.py` | Translate cell-line RidgeCV drug-sensitivity models to clinical expression cohorts via cross-platform Z-score harmonization | [Usage](#pgx_predict_cohortpy) |

---

## `pgx_biomarker.py`

### When to Use
- Screen somatic alterations (MAF file or binary gene x sample matrix via Welch t-test, Mann-Whitney U, and Cohen's d) or continuous expression / pathway matrices (Spearman rho) against drug sensitivity metrics (IC50/LN_IC50/AUC/AAC) with explicit sensitivity polarity and BH FDR.

### How to Use
```bash
python ./scripts/pgx_biomarker.py \
  --drug_response <drug_response> \
  --features <features> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `pgx_predict_cohort.py`

### When to Use
- Translate reference cell-line drug sensitivity models to clinical tumor expression cohorts using cross-platform gene-wise Z-score / empirical-Bayes harmonization and 5-fold cross-validated RidgeCV, flagging drugs with CV Pearson r < min_cv_r as low_predictability_warning.

### How to Use
```bash
python ./scripts/pgx_predict_cohort.py \
  --train_expr <train_expr> \
  --train_response <train_response> \
  --clinical_expr <clinical_expr> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Metric polarity (`--higher_is_sensitive`)**: Confirm whether lower values indicate greater sensitivity (`IC50`, `LN_IC50`, `AUC`: `--higher_is_sensitive false`) or higher values do (`AAC`, `1 - AUC`: `--higher_is_sensitive true`)—inverting polarity flips every sensitivity/resistance call.
- **Tissue-lineage confounding**: Pan-cancer biomarker screens can confound tissue-specific mutations (e.g., `BRAF` in melanoma) with lineage-intrinsic drug sensitivity; flag lineage confounding when tissue covariates are absent.
- **Cross-cohort predictability gate**: In `pgx_predict_cohort.py`, never report clinical predictions for drugs failing cross-validated cell-line accuracy (`cv_pearson_r < min_cv_r` or `low_predictability_warning: true`).
