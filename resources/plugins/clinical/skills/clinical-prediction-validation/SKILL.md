---
name: clinical-prediction-validation
description: >-
  Evaluate diagnostic ROC/PR curves with DeLong comparison and Youden cutoffs,
  calibration curves with Brier score and decision curve analysis (DCA),
  clinical nomograms, and restricted cubic spline (RCS) non-linearity tests.
phi:
  environment: plugin:clinical
  tools: ./tools.yaml
  attachTo:
    - Clinical
---

# Role & Scope

Evaluate diagnostic ROC/PR curves with DeLong comparison and Youden cutoffs, calibration curves with Brier score and decision curve analysis (DCA), clinical nomograms, and restricted cubic spline (RCS) non-linearity tests. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../../lib/_common.R <skill_dir>/../../../lib/_pred_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `clin_diagnostic_roc.R` | Evaluate diagnostic biomarkers via empirical ROC/PR AUC, DeLong comparison, Youden cutoff, and sensitivity/specificity | [Usage](#clin_diagnostic_rocr) |
| `clin_calibration_dca.R` | Assess TRIPOD calibration (intercept, slope, Brier score) and Vickers Decision Curve Analysis (net benefit) | [Usage](#clin_calibration_dcar) |
| `clin_nomogram.R` | Build multivariable Cox PH or Logistic clinical prediction nomogram with point scale and landmark survival probabilities | [Usage](#clin_nomogramr) |
| `clin_rcs.R` | Fit Harrell's Restricted Cubic Spline (3–5 knots) for linear, logistic, or Cox PH models with non-linearity test | [Usage](#clin_rcsr) |
| `clin_lasso_cox.R` | High-dimensional LASSO / Elastic-Net penalized Cox regression (`glmnet`) for survival signature selection & risk scoring | [Usage](#clin_lasso_coxr) |

---

## `clin_diagnostic_roc.R`

### When to Use
- Evaluate 1 or more continuous diagnostic biomarkers / risk scores against a binary clinical outcome: empirical ROC AUC with exact Sun & Xu / DeLong (1988) 95% CIs, paired two-sided DeLong Z-tests with BH FDR comparing each predictor to the reference predictor, PR-AUC with bootstrap 95% CI, and 2x2 sensitivity/specificity/PPV/NPV/LR+/LR- with Wilson 95% CIs.

### How to Use
```bash
Rscript ./scripts/clin_diagnostic_roc.R \
  --clinical <clinical> \
  --outcome_col <outcome_col> \
  --predictors <predictors> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_calibration_dca.R`

### When to Use
- TRIPOD calibration diagnostics and Vickers Decision Curve Analysis (DCA) for predicted probabilities (prob_col) or leak-free stratified K-fold out-of-fold L2 logistic regression on features: computes Brier score, scaled Brier (IPA), E/O ratio, calibration-in-the-large, calibration slope, Hosmer-Lemeshow test, and DCA net benefit / interventions avoided.

### How to Use
```bash
Rscript ./scripts/clin_calibration_dca.R \
  --clinical <clinical> \
  --outcome_col <outcome_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_nomogram.R`

### When to Use
- Build a multivariable Cox PH (with Breslow baseline survival at landmark horizons) or Logistic clinical prediction alignment nomogram: exports a 0-100 point scorecard per predictor, exact Total Points to predicted event probability / landmark survival lookup table, EPV check, and publication-ready nomogram figure.

### How to Use
```bash
Rscript ./scripts/clin_nomogram.R \
  --clinical <clinical> \
  --predictors <predictors> \
  --outcome_col <outcome_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_rcs.R`

### When to Use
- Fit Harrell's Restricted Cubic Spline (RCS) regression (3, 4, or 5 knots) for linear, logistic, or Cox PH models with optional covariate adjustment: performs Overall Association and Non-Linearity Wald chi-square tests and computes delta-method 95% CI dose-response curves relative to ref_value.

### How to Use
```bash
Rscript ./scripts/clin_rcs.R \
  --clinical <clinical> \
  --exposure_col <exposure_col> \
  --outcome_col <outcome_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_lasso_cox.R`

### When to Use
- Select parsimonious survival biomarker or gene signatures from high-dimensional clinical or molecular matrices (`--matrix` or `--features`) via stratified K-fold cross-validated LASSO / Elastic-Net Cox regression (`glmnet::cv.glmnet`). Reports both apparent and leak-free out-of-fold Harrell C-index, univariate Cox context, and exports `lasso_cox_risk_scores.tsv` directly usable in `clin_km.R`, `clin_time_roc.R`, and `clin_nomogram.R`.

### How to Use
```bash
Rscript ./scripts/clin_lasso_cox.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --event_col <event_col> \
  --matrix <molecular_matrix> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `lasso_cox_features.tsv`, `lasso_cox_risk_scores.tsv`, and `clin_lasso_cox.png` before proceeding.

---

# Pitfalls & Troubleshooting

- Assess both discrimination (AUC/C-index) and calibration (slope, intercept, Brier score) plus clinical net benefit (DCA) per TRIPOD.
- Avoid categorizing continuous predictors before testing non-linearity with `clin_rcs.R`.
