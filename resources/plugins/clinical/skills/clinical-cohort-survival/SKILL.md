---
name: clinical-cohort-survival
description: >-
  De-identify HIPAA Safe Harbor clinical tables, audit cohort and survival
  inputs, generate baseline Table 1 with SMD balance, fit Kaplan-Meier curves,
  multivariable Cox PH models, Fine-Gray/Aalen-Johansen competing-risk models,
  and time-dependent ROC.
phi:
  environment: plugin:clinical
  tools: ./tools.yaml
  attachTo:
    - Clinical
---

# Role & Scope

De-identify HIPAA Safe Harbor clinical tables, audit cohort and survival inputs, generate baseline Table 1 with SMD balance, fit Kaplan-Meier curves, multivariable Cox PH models, Fine-Gray/Aalen-Johansen competing-risk models, and time-dependent ROC. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../../lib/_common.R <skill_dir>/../../../lib/_pred_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `clin_deidentify.R` | Offline zero-network PHI scanner and deterministic de-identification preserving survival intervals | [Usage](#clin_deidentifyr) |
| `clin_inspect.R` | Inspect clinical cohort tables, normalize event/time coding, and audit missingness & molecular overlap | [Usage](#clin_inspectr) |
| `clin_table1.R` | Generate stratified Baseline Characteristics Table (Table 1) with SMD, parametric/non-parametric tests, and missingness | [Usage](#clin_table1r) |
| `clin_km.R` | Compute Kaplan-Meier curves with log-log Greenwood 95% CIs, median survival, risk table, and log-rank test | [Usage](#clin_kmr) |
| `clin_cox.R` | Fit univariable/multivariable Breslow Cox PH models with Schoenfeld PH diagnostics, EPV guard, and forest plot | [Usage](#clin_coxr) |
| `clin_competing_risk.R` | Compute Aalen-Johansen Cumulative Incidence Functions (CIF) and Gray's test under competing risks | [Usage](#clin_competing_riskr) |
| `clin_time_roc.R` | Evaluate time-dependent ROC/AUC (Uno IPCW) and C-index with leak-free stratified K-fold validation | [Usage](#clin_time_rocr) |
| `clin_longitudinal_lmm.R` | Longitudinal repeated-measures REML LMM/MMRM (`nlme::lme`) with Group × Time LRT, marginal contrasts & ICC | [Usage](#clin_longitudinal_lmmr) |

---

## `clin_deidentify.R`

### When to Use
- Offline zero-network PHI scanner and deterministic de-identification tool for Chinese and English clinical CSV/TSV tables. Drops direct identifiers (names, national IDs, phones, emails), pseudonymizes MRNs into salted SUBJ_* IDs, and applies consistent per-patient date shifts so derived follow-up/survival intervals remain exact. Supports --check_only gate mode before survival modeling.

### How to Use
```bash
Rscript ./scripts/clin_deidentify.R \
  --clinical <clinical>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_inspect.R`

### When to Use
- Inspect a clinical cohort table (TSV/CSV) and optional molecular matrix: normalize event coding (0/1, Dead/Alive, 1:DECEASED), check survival time positivity and infer units (days/months/years), estimate reverse-KM median follow-up, compute Events-Per-Variable (EPV) budget, and summarize missingness and molecular sample overlap. Call first on every cohort.

### How to Use
```bash
Rscript ./scripts/clin_inspect.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --event_col <event_col>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_table1.R`

### When to Use
- Build a publication-ready Baseline Characteristics Table (Table 1), optionally stratified by group_col: auto-detects continuous vs categorical variables, tests normality via Shapiro-Wilk to report both Mean +/- SD and Median [IQR], runs Welch/ANOVA or Mann-Whitney/Kruskal and Fisher's exact or chi-square tests, and computes two-group SMD.

### How to Use
```bash
Rscript ./scripts/clin_table1.R \
  --clinical <clinical> \
  --variables <variables> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_km.R`

### When to Use
- Compute exact Kaplan-Meier survival curves with log-log Greenwood 95% confidence intervals, Brookmeyer-Crowley median survival CIs, landmark survival probabilities, exact 2-group or multi-group log-rank test, and a two-panel KM curve + aligned Number-at-Risk figure. Supports either a categorical group_col or pre-specified quantile cutoffs of biomarker_col.

### How to Use
```bash
Rscript ./scripts/clin_km.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --event_col <event_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_cox.R`

### When to Use
- Fit Breslow partial-likelihood univariable and/or multivariable Cox proportional-hazards regression models: outputs Hazard Ratios (HR), 95% Wald CIs, p-values, BH FDR (for univariable screens), Harrell's C-index, Schoenfeld residual proportional-hazards diagnostics, EPV checks, and a publication-ready HR forest plot.

### How to Use
```bash
Rscript ./scripts/clin_cox.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --event_col <event_col> \
  --covariates <covariates> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_competing_risk.R`

### When to Use
- Competing risks survival analysis: compute overall and group-stratified Aalen-Johansen Cumulative Incidence Functions (CIF) for primary and competing events with 95% CIs, quantify naive 1-KM overestimation bias, run Gray's k-sample subdistribution test, and fit multivariable Fine-Gray IPCW subdistribution hazard regression (sHR, robust sandwich 95% CI).

### How to Use
```bash
Rscript ./scripts/clin_competing_risk.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --status_col <status_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_time_roc.R`

### When to Use
- Evaluate a pre-computed continuous risk score (score_col) OR fit a leak-free stratified K-fold cross-validated L2-penalized multivariable Cox risk signature (feature_cols), computing IPCW time-dependent ROC curves and AUCs at clinical landmarks (e.g. 1, 3, 5 years or 12, 36, 60 months) plus out-of-fold median high/low risk KM log-rank separation.

### How to Use
```bash
Rscript ./scripts/clin_time_roc.R \
  --clinical <clinical> \
  --time_col <time_col> \
  --event_col <event_col> \
  --landmarks <landmarks> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_longitudinal_lmm.R`

### When to Use
- Analyze repeated-measures clinical trials or serial biomarker cohorts using REML Linear Mixed-Effects Models / MMRM (`nlme::lme`; Laird & Ware 1982; Mallinckrodt 2008) with formal ML Group × Time interaction LRT, visit-specific marginal contrasts + 95% CIs, and subject-level ICC.

### How to Use
```bash
Rscript ./scripts/clin_longitudinal_lmm.R \
  --input data/longitudinal_biomarker.tsv \
  --subject_col subject_id --time_col visit \
  --outcome_col biomarker --group_col arm \
  --case Drug --control Placebo \
  --time_mode factor --covariates age,sex \
  --output_dir results/longitudinal_lmm
```
Verify `interaction_lrt_p`, `icc`, `lmm_fixed_effects.tsv`, `lmm_visit_contrasts.tsv`, and `longitudinal_trajectories.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- Run `clin_deidentify.R` before analyzing any table containing PHI (names, MRNs, exact dates, ZIP codes, ages >89).
- Always verify event coding (`0/1` or `0/1/2` for competing risks) and time units via `clin_inspect.R` before fitting Cox or KM models.
- Report Schoenfeld residual proportional-hazards violations honestly instead of relying on unadjusted HRs.
