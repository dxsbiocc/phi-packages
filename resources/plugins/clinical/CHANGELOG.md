# Changelog — clinical

## [2.0.0] - 2026-12-15

### Changed
- Migrated all clinical analysis scripts to the unified R 4.5 + Bioconductor 3.22 (`phi-r`) environment (`environments/r.yaml` and `environments/environment.yml`).
- Added longitudinal linear mixed-effects modeling (`clin_longitudinal_lmm`) and LASSO-penalized Cox proportional hazards modeling (`clin_lasso_cox`).

## [1.0.0] - 2026-12-14

### Changed
- Refactored `clinical` to the modular 4-skill architecture (`clinical-workflow` orchestrator + `clinical-cohort-survival`, `clinical-prediction-validation`, `clinical-causal-evidence`).
- Extracted shared utilities to `lib/` and moved tool parameter specifications into declarative `tools.yaml` manifests.

## 0.2.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.2.0 (2026-11-26)

Expanded `prediction-causal-workflow` from 5 to 8 tools (14 `clin_*` tools total across the plugin):

- `clin_sample_size`: prospective clinical trial & diagnostic accuracy sample-size and power calculator supporting `survival_logrank` (Schoenfeld 1983, event-rate or accrual + follow-up Simpson integration), `two_proportions` (Fleiss/Casagrande superiority & Farrington-Manning 1990 restricted-MLE non-inferiority), `two_means` (exact non-central $t$-distribution), and `diagnostic_auc` (Hanley & McNeil 1982), with dropout inflation and conservative/target/optimistic power-curve grids.
- `clin_subgroup_interaction`: NEJM/Lancet-style subgroup forest plot with formal multiplicative interaction testing ($P_{\text{interaction}}$ via likelihood-ratio / joint Wald $\chi^2$) and BH-FDR multiplicity control across Cox PH, Logistic, and Linear models.
- `clin_nomogram`: multivariable Cox PH (with Breslow baseline survival at landmark horizons) and Logistic clinical prediction nomogram builder exporting a `0–100` point scorecard, exact Total Points $\to$ predicted probability / landmark survival lookup table, EPV check, and alignment nomogram figure.

## 0.1.0 (2026-11-26)

Initial unified release consolidating survival biostatistics and prediction/causal/meta-analysis workflows (`toolPrefix: clin`, agent `Clinical`, private locked environment `plugin:clinical`):

- **Survival workflow (`survival-workflow`, 6 tools)**:
  - `clin_inspect`: clinical survival cohort QC, event-coding normalization, reverse-KM follow-up, EPV budget, and molecular matrix sample overlap.
  - `clin_table1`: stratified Table 1 with Shapiro-Wilk normality routing, Welch/ANOVA/Mann-Whitney/Kruskal-Wallis, Fisher/$\chi^2$, and SMD.
  - `clin_km`: Kaplan-Meier curves with log-log Greenwood 95% CIs, exact k-group log-rank test, median survival CIs, landmark rates, and Number-at-Risk subplot.
  - `clin_cox`: Breslow univariable/multivariable Cox PH regression, Harrell's C-index, Schoenfeld PH diagnostics, and HR forest plot.
  - `clin_time_roc`: leak-free K-fold L2-Cox risk scoring and IPCW time-dependent ROC evaluation.
  - `clin_competing_risk`: Aalen-Johansen CIF, naive `1 - KM` overestimation audit, Gray's test, and Fine-Gray IPCW `sHR` regression.
- **Prediction, causal & meta-analysis workflow (`prediction-causal-workflow`, 5 tools)**:
  - `clin_diagnostic_roc`: DeLong ROC variance & paired DeLong comparison, PR-AUC bootstrap CIs, and 2×2 diagnostic metrics with Wilson CIs.
  - `clin_calibration_dca`: TRIPOD calibration slope/CITL/Brier/IPA/HL diagnostics and Vickers Decision Curve Analysis (DCA).
  - `clin_psm_iptw`: positivity check, 1:$k$ caliper PSM, stabilized IPTW with ESS, Love-plot SMD audit, and causal treatment effect estimation.
  - `clin_rcs`: Harrell's Restricted Cubic Splines for linear/logistic/Cox models with overall & non-linearity Wald tests.
  - `clin_meta`: Fixed/DL/PM/HKSJ random-effects meta-analysis, 95% prediction interval, Egger's test, subgroups, Leave-One-Out, and forest/funnel plots.
- All file-producing tools emit contract-1.0.0 `.phi-artifact.json` descriptors and validate against JSON output schemas.
