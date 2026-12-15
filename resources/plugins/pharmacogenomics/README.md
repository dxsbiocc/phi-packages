# pharmacogenomics · 1.0.0

Pharmacogenomics, high-throughput drug screening, cross-cohort drug sensitivity prediction, and combination therapy synergy plugin (`toolPrefix: pgx`, agent `Pharmacogenomics`) in a locked offline Python environment (`plugin:pharmacogenomics`: Python 3.13 + `pandas/numpy/scipy/scikit-learn/matplotlib-base`).


## Architecture (v1.0.0)

Organized into focused skills with shared helpers in `lib/` and declarative `tools.yaml` manifests:

- **`pgx-preprocess-curves`** — Audit HTS screening plates (Z'-factor, SSMD, positive/negative control separation, edge effects) and fit 4-parameter logistic (4PL) dose-response curves for IC50, EC50, AUC, Emax, and R^2 quality metrics (`tools.yaml`: `hts_qc`, `dose_response`, `nca_pk`, `pk_sim`, `pkpd_link`).
- **`pgx-synergy`** — Quantify pairwise drug-combination synergy and antagonism surfaces across dose matrices using Bliss independence, Loewe additivity, HSA, and ZIP reference models (`tools.yaml`: `synergy`).
- **`pgx-biomarker-cohort`** — Identify genomic/expression drug-sensitivity biomarkers with BH-FDR and tissue covariate adjustment, and train/evaluate cross-validated ridge/elastic-net cohort drug-response predictors (`tools.yaml`: `biomarker`, `predict_cohort`).

## Relationship with `pharmacogenomics` MCP connector

- **Upstream database lookup (`resources/connectors/mcp-servers/pharmacogenomics`)**: queries public GDSC, PRISM/DepMap, PharmGKB, and CPIC reference records.
- **Local quantitative modeling & cohort integration (this plugin, 8 `pgx_*` tools)**:
  - `pgx_nca_pk`: non-compartmental pharmacokinetic analysis (AUC_last, AUC_inf, Cmax, Tmax, t1/2, CL/F, Vz/F).
  - `pgx_pk_sim`: 1- and 2-compartment oral/IV pharmacokinetic dosing simulation and steady-state trough/peak profiling.
  - `pgx_pkpd_link`: PK/PD Emax and indirect-response link modeling connecting drug exposure to biomarker/efficacy response.
  - `pgx_hts_qc`: high-throughput screening plate QC (`Zhang's Z'-factor`, `SSMD`, `S/B`, control `CV%`, row/column ANOVA & edge-effect spatial diagnostics), optional Tukey two-way median polish `B-score` normalization, `% inhibition`, and robust MAD hit calling.
  - `pgx_dose_response`: fit 4-parameter log-logistic Hill curves ($E_0, E_{\infty}, \text{EC}_{50}, h$) across compound–cell-line screens, compute relative $\text{EC}_{50}$, absolute $\text{IC}_{50}$, normalized trapezoidal `AUC` & `AAC`, $R^2$, and flag `beyond_tested_range` whenever $\text{IC}_{50} > \max(\text{dose})$.
  - `pgx_synergy`: evaluate 2D drug-combination viability matrices under **HSA**, **Bliss Independence**, **Loewe Additivity**, and **ZIP (Zero Interaction Potency)** models (`> 10` synergistic, `-10..10` additive, `< -10` antagonistic), exporting full synergy matrices and 2-panel landscape heatmaps.
  - `pgx_biomarker`: screen somatic mutations/CNVs (MAF or binary matrix via Welch $t$ / Mann-Whitney + Cohen's $d$) or continuous expression/pathway scores (Spearman $\rho$) against drug sensitivity (`IC50`/`LN_IC50`/`AUC`/`AAC`) with explicit sensitivity polarity enforcement and BH FDR control.
  - `pgx_predict_cohort`: `oncoPredict`/Geeleher-inspired cross-cohort pharmacogenomic translation using gene-wise Z-score/empirical-Bayes harmonization and 5-fold cross-validated `RidgeCV` trained on reference cell lines to predict clinical tumor drug sensitivity with `low_predictability_warning` flags.
