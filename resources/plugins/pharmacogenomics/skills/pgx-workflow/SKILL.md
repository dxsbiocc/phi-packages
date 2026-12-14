---
name: pgx-workflow
description: >-
  Orchestrate high-throughput drug-screening and pharmacogenomics workflows in
  Python: audit HTS plate QC (Z'-factor, SSMD, edge effects), fit 4PL
  dose-response curves (IC50/EC50/AUC/GR50), quantify drug-combination synergy
  (Bliss/Loewe/HSA/ZIP), discover genomic/transcriptomic sensitivity
  biomarkers, and predict cohort drug response; route to
  pgx-preprocess-curves, pgx-synergy, and pgx-biomarker-cohort.
phi:
  attachTo:
    - Pharmacogenomics
---

# Role & Scope

You orchestrate HTS plate QC, dose-response modeling, drug-combination synergy analysis, and pharmacogenomic biomarker/cohort prediction workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Audit HTS screening plates (Z'-factor, SSMD, positive/negative control separation, edge effects) and fit 4-parameter logistic (4PL) dose-response curves for IC50, EC50, AUC, Emax, and R^2 quality metrics | `pgx-preprocess-curves` (`pgx_hts_qc.py`, `pgx_dose_response.py`) | Audit HTS screening plates (Z'-factor, SSMD, positive/negative control separation, edge effects) and fit 4-parameter logistic (4PL) dose-response curves for IC50, EC50, AUC, Emax, and R^2 quality metrics. |
| Quantify pairwise drug-combination synergy and antagonism surfaces across dose matrices using Bliss independence, Loewe additivity, HSA, and ZIP reference models | `pgx-synergy` (`pgx_synergy.py`) | Quantify pairwise drug-combination synergy and antagonism surfaces across dose matrices using Bliss independence, Loewe additivity, HSA, and ZIP reference models. |
| Identify genomic/expression drug-sensitivity biomarkers with BH-FDR and tissue covariate adjustment, and train/evaluate cross-validated ridge/elastic-net cohort drug-response predictors | `pgx-biomarker-cohort` (`pgx_biomarker.py`, `pgx_predict_cohort.py`) | Identify genomic/expression drug-sensitivity biomarkers with BH-FDR and tissue covariate adjustment, and train/evaluate cross-validated ridge/elastic-net cohort drug-response predictors. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Clinical CPIC germline star-allele calling lives in `clinical-germline` (`germ_pgx_star_allele.py`).
- In-vivo PK/PD compartmental modeling and clinical dosing recommendations are out of scope.

# Pitfalls & Troubleshooting

- Verify concentration units (uM vs nM vs log10 M) and viability vs inhibition direction before running `pgx_dose_response.py` or `pgx_synergy.py`.
