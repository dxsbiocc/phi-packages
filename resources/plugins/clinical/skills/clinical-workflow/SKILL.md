---
name: clinical-workflow
description: >-
  Orchestrate end-to-end clinical epidemiology, survival,
  diagnostic/prognostic prediction, and causal inference workflows in Python:
  enforce HIPAA Safe Harbor de-identification, proportional-hazards and
  competing-risk checks, calibration/DCA validation, propensity-score balance
  audits, and route to clinical-cohort-survival,
  clinical-prediction-validation, and clinical-causal-evidence.
phi:
  attachTo:
    - Clinical
---

# Role & Scope

You orchestrate clinical biostatistics, survival analysis, prediction model validation, and observational causal inference workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| De-identify HIPAA Safe Harbor clinical tables, audit cohort and survival inputs, generate baseline Table 1 with SMD balance, fit Kaplan-Meier curves, multivariable Cox PH models, Fine-Gray/Aalen-Johansen competing-risk models, and time-dependent ROC | `clinical-cohort-survival` (`clin_deidentify.py`, `clin_inspect.py`, `clin_table1.py`, `clin_km.py`, `clin_cox.py`, `clin_competing_risk.py`, `clin_time_roc.py`) | De-identify HIPAA Safe Harbor clinical tables, audit cohort and survival inputs, generate baseline Table 1 with SMD balance, fit Kaplan-Meier curves, multivariable Cox PH models, Fine-Gray/Aalen-Johansen competing-risk models, and time-dependent ROC. |
| Evaluate diagnostic ROC/PR curves with DeLong comparison and Youden cutoffs, calibration curves with Brier score and decision curve analysis (DCA), clinical nomograms, and restricted cubic spline (RCS) non-linearity tests | `clinical-prediction-validation` (`clin_diagnostic_roc.py`, `clin_calibration_dca.py`, `clin_nomogram.py`, `clin_rcs.py`) | Evaluate diagnostic ROC/PR curves with DeLong comparison and Youden cutoffs, calibration curves with Brier score and decision curve analysis (DCA), clinical nomograms, and restricted cubic spline (RCS) non-linearity tests. |
| Perform propensity-score matching and IPTW with Love-plot SMD balance checks, prespecified subgroup interaction forest plots, fixed/random-effects meta-analysis with I^2/Egger tests, and clinical study sample-size/power calculations | `clinical-causal-evidence` (`clin_psm_iptw.py`, `clin_subgroup_interaction.py`, `clin_meta.py`, `clin_sample_size.py`) | Perform propensity-score matching and IPTW with Love-plot SMD balance checks, prespecified subgroup interaction forest plots, fixed/random-effects meta-analysis with I^2/Egger tests, and clinical study sample-size/power calculations. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Longitudinal mixed-effects models (GLMM/GEE), time-varying covariate Cox models, and Bayesian hierarchical adaptive trials are out of scope.
- External regulatory submission validation (FDA/EMA CDISC ADaM/SDTM) requires dedicated clinical trial systems.

# Pitfalls & Troubleshooting

- Never analyze raw EHR tables with direct identifiers before running `clin_deidentify.py`.
- Distinguish observational causal associations (`clin_psm_iptw.py`) from randomized trial efficacy and disclose unmeasured confounding risks.
