---
name: mr-workflow
description: >-
  Orchestrate two-sample Mendelian Randomization and Bayesian colocalization
  workflows in Python: audit exposure/outcome GWAS summary statistics and
  instrument strength (F-stat), harmonize effect alleles and palindromic SNPs,
  run IVW/MR-Egger/weighted-median/Steiger sensitivity analyses, and test
  shared causal variants (coloc ABF); route to mr-preprocess,
  mr-causal-estimation, and mr-colocalization.
phi:
  attachTo:
    - MendelianRandomization
---

# Role & Scope

You orchestrate two-sample Mendelian Randomization (STROBE-MR) and Bayesian genetic colocalization workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Audit GWAS summary statistics, select genome-wide significant instruments with F-statistic weak-instrument checks and distance clumping, and harmonize exposure/outcome effect alleles, strands, and palindromic EAFs | `mr-preprocess` (`mr_gwas_qc.py`, `mr_harmonize.py`) | Audit GWAS summary statistics, select genome-wide significant instruments with F-statistic weak-instrument checks and distance clumping, and harmonize exposure/outcome effect alleles, strands, and palindromic EAFs. |
| Estimate two-sample MR causal effects via IVW (random/fixed), MR-Egger (with pleiotropy intercept test), weighted median, weighted mode, Cochran's Q heterogeneity, leave-one-out diagnostics, and Steiger directionality | `mr-causal-estimation` (`mr_estimate.py`) | Estimate two-sample MR causal effects via IVW (random/fixed), MR-Egger (with pleiotropy intercept test), weighted median, weighted mode, Cochran's Q heterogeneity, leave-one-out diagnostics, and Steiger directionality. |
| Run Giambartolomei Bayesian colocalization (Wakefield ABF: PP.H0–PP.H4) at candidate cis/trans loci | `mr-colocalization` (`mr_coloc.py`) | Run Giambartolomei Bayesian colocalization (Wakefield ABF: PP.H0–PP.H4) at candidate cis/trans loci to distinguish a shared causal variant from LD confounding. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Multivariable MR (MVMR), LD-matrix PLINK clumping with external 1000G panels, and SuSiE multi-signal colocalization require external LD reference panels.

# Pitfalls & Troubleshooting

- Verify exposure and outcome GWAS ancestry match and disclose any sample-overlap risk before interpreting MR p-values.
