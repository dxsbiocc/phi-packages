---
name: clinical-causal-evidence
description: >-
  Perform propensity-score matching and IPTW with Love-plot SMD balance
  checks, prespecified subgroup interaction forest plots, fixed/random-effects
  meta-analysis with I^2/Egger tests, and clinical study sample-size/power
  calculations.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Clinical
---

# Role & Scope

Perform propensity-score matching and IPTW with Love-plot SMD balance checks, prespecified subgroup interaction forest plots, fixed/random-effects meta-analysis with I^2/Egger tests, and clinical study sample-size/power calculations. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <skill_dir>/../../../lib/_pred_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `clin_psm_iptw.py` | Perform propensity score 1:k caliper matching (PSM) and stabilized truncated IPTW with Love plot SMD balance check | [Usage](#clin_psm_iptwpy) |
| `clin_subgroup_interaction.py` | Estimate stratified subgroup treatment effects with formal multiplicative interaction p-values and forest plot | [Usage](#clin_subgroup_interactionpy) |
| `clin_meta.py` | Run fixed-effect and random-effects (DL/PM/HKSJ) meta-analysis with I², Q, Egger funnel test, and leave-one-out | [Usage](#clin_metapy) |
| `clin_sample_size.py` | Calculate prospective sample size and statistical power for survival log-rank (Schoenfeld), two-mean, and two-proportion designs | [Usage](#clin_sample_sizepy) |

---

## `clin_psm_iptw.py`

### When to Use
- Propensity score causal inference via greedy 1:k caliper matching (PSM) and stabilized truncated Inverse Probability of Treatment Weighting (IPTW): checks positivity/common support, computes unweighted/PSM/IPTW covariate SMDs (flagging |SMD| >= 0.10), exports matched cohort, and estimates causal treatment effects for continuous, binary, or survival outcomes.

### How to Use
```bash
python ./scripts/clin_psm_iptw.py \
  --clinical <clinical> \
  --treatment_col <treatment_col> \
  --covariates <covariates> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_subgroup_interaction.py`

### When to Use
- Stratified subgroup effect estimation and formal multiplicative treatment-by-subgroup interaction testing (P for interaction via LRT / joint Wald chi-square) with BH-FDR multiplicity control and NEJM/Lancet-style subgroup forest plot across Cox PH, Logistic, and Linear models.

### How to Use
```bash
python ./scripts/clin_subgroup_interaction.py \
  --clinical <clinical> \
  --exposure_col <exposure_col> \
  --subgroups <subgroups> \
  --outcome_col <outcome_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_meta.py`

### When to Use
- Study-level Fixed-Effect and Random-Effects (DerSimonian-Laird, Paule-Mandel, and Hartung-Knapp-Sidik-Jonkman) meta-analysis from pre-computed effect sizes/SEs/CIs or 2x2 contingency counts (with Haldane-Anscombe 0.5 continuity correction): reports Q, I^2, tau^2, 95% prediction interval, Egger's test, subgroup Q_between, Leave-One-Out sensitivity, and forest + funnel plots.

### How to Use
```bash
python ./scripts/clin_meta.py \
  --studies <studies> \
  --study_col <study_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `clin_sample_size.py`

### When to Use
- Prospective clinical study sample-size and statistical power calculator across survival_logrank (Schoenfeld 1983), two_proportions (Fleiss/Casagrande superiority and Farrington-Manning 1990 non-inferiority), two_means (exact non-central t-distribution), and diagnostic_auc (Hanley & McNeil 1982), with dropout inflation and conservative/target/optimistic power curves.

### How to Use
```bash
python ./scripts/clin_sample_size.py \
  --design <design> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Check post-matching/IPTW covariate balance (`|SMD| < 0.1`) and common-support overlap before interpreting causal effect estimates.
- Always report interaction p-values (`p_interaction`) rather than separate within-subgroup p-values when claiming effect modification.
