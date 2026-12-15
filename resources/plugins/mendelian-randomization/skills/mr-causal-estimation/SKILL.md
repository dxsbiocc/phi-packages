---
name: mr-causal-estimation
description: >-
  Estimate two-sample MR causal effects via IVW (random/fixed), MR-Egger (with
  pleiotropy intercept test), weighted median, weighted mode, Cochran's Q
  heterogeneity, leave-one-out diagnostics, and Steiger directionality.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MendelianRandomization
---

# Role & Scope

Estimate two-sample MR causal effects via IVW (random/fixed), MR-Egger (with pleiotropy intercept test), weighted median, weighted mode, Cochran's Q heterogeneity, leave-one-out diagnostics, and Steiger directionality. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mr_estimate.py` | Estimate two-sample MR causal effects (IVW MRE/FE, MR-Egger + intercept, Weighted Median/Mode, Q/I², LOO, and Steiger) | [Usage](#mr_estimatepy) |
| `mr_mvmr.py` | Run Multivariable Mendelian Randomization (MVMR-IVW, MVMR-Egger, Sanderson-Windmeijer conditional F_SW) across K >= 2 correlated exposures | [Usage](#mr_mvmrpy) |
| `mr_presso.py` | Run MR-PRESSO Global horizontal pleiotropy test, per-SNP Bonferroni Outlier detection, Outlier-corrected IVW, and Distortion test | [Usage](#mr_pressopy) |
| `mr_mediation.py` | Run Two-Step Mediation MR (direct/indirect effect decomposition, mediation proportion %, Delta/Sobel + bootstrap 95% CIs, BH-FDR) | [Usage](#mr_mediationpy) |
| `mr_bidirectional_steiger.py` | Run Bidirectional Two-Sample MR (X -> Y & Y -> X) + Hemani et al. (2017) MR-Steiger directionality test and per-SNP Steiger filtering | [Usage](#mr_bidirectional_steigerpy) |

---

## `mr_estimate.py`

### When to Use
- Run Two-Sample Mendelian Randomization on harmonized_instruments.tsv: multiplicative random-effects IVW, fixed-effects IVW (or Wald ratio for 1 SNP), MR-Egger + intercept pleiotropy test, Weighted Median, Simple & Weighted Mode, Cochran's Q & I^2 heterogeneity, residual outlier flags, Leave-One-Out sensitivity, global Steiger test, and 4-panel MR plots.

### How to Use
```bash
python ./scripts/mr_estimate.py \
  --harmonized <harmonized> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `mr_mvmr.py`

### When to Use
- Multivariable Mendelian Randomization (Sanderson et al. 2019, 2021) across `K >= 2` correlated exposures: multiplicative random-effects MVMR-IVW direct causal effects, MVMR-Egger pleiotropy intercept test, Cochran's `Q_A`, and exact Sanderson-Windmeijer conditional F-statistics (`F_SW < 10` flags weak conditional instruments).

### How to Use
```bash
python ./scripts/mr_mvmr.py \
  --mvmr_input <mvmr_wide_table> \
  --exposures LDL,HDL,TG \
  --output_dir <output_dir>
```

---

# Pitfalls & Troubleshooting

- **Never rely on IVW alone (STROBE-MR)**: Always report directional concordance across IVW (MRE/FE), Weighted Median, and MR-Egger, plus the MR-Egger intercept p-value (`p < 0.05` flags directional horizontal pleiotropy).
- **Heterogeneity & outlier dominance**: Inspect Cochran's `Q`, `I²`, and Leave-One-Out (`mr_singlesnp_loo.tsv`)—a single influential SNP driving the IVW estimate invalidates broad polygenic causal claims.
- **Reverse causation & sample overlap**: Check the global Steiger directionality test (`correct_causal_direction`) and flag overlapping exposure/outcome biobanks (e.g., UKB-on-UKB), which bias weak instruments toward the observational estimate.
