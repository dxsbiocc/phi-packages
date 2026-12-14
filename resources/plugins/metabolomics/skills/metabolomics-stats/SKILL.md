---
name: metabolomics-stats
description: >-
  Multivariate and univariate statistical modeling for untargeted LC-MS
  metabolomics and lipidomics: unsupervised PCA, supervised PLS-DA & binary
  OPLS-DA with VIP, Q2, label-permutation p-values and S-plot (ropls),
  scale-aware univariate tests (Welch, Wilcoxon, paired tests, Kruskal-Wallis,
  and limma covariate-adjusted models with BH FDR & volcano plot), and
  clustered z-score heatmaps.
phi:
  environment: plugin:metabolomics
  tools: ./tools.yaml
  attachTo:
    - Metabolomics
---

# Role & Scope

Quantify global group separation, validate supervised biomarker models against overfitting, and identify statistically significant differential metabolites. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard scripts directly from the plugin. Whenever you need custom contrasts, multi-factor interaction models, or publication figure customizations, copy the script + `../../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mb_multivariate.R` | PCA, PLS-DA & binary OPLS-DA (`ropls`) with VIP, $R^2Y$/$Q^2$, permutation $p$, and S-plot | [Usage](#mb_multivariater) |
| `mb_univariate.R` | Scale-aware Welch/Wilcoxon, paired, Kruskal-Wallis & `limma` covariate-adjusted DE + volcano | [Usage](#mb_univariater) |
| `mb_plot.R` | Row z-score clustered heatmap of top variable or top differential features | [Usage](#mb_plotr) |

---

## `mb_multivariate.R`

### When to Use
- Run on a **complete (imputed), normalized, log-transformed** matrix from `mb_preprocess.R`.
- Pooled QC samples are optionally shown in unsupervised PCA (`--include_qc_in_pca true`) to verify tight technical clustering, and are **always excluded** from supervised PLS-DA and OPLS-DA.
- Default `--scale pareto` balances high- and low-abundance metabolites without amplifying baseline noise; use `--scale uv` when all features should have equal weight.
- Always check `q2_cum` and permutation `perm_p_q2` before interpreting VIP > 1 markers.

### How to Use
```bash
Rscript ./scripts/mb_multivariate.R \
  --input results/preprocess/preprocessed_matrix.tsv \
  --metadata data/samples.tsv \
  --group_col group --method auto --scale pareto --n_perm 100 \
  --output_dir results/multivariate
```
Verify `pca_scores.png`, `plsda_vip.tsv`, `oplsda_splot.tsv` (for 2-group designs), and permutation `perm_p_q2` in stdout JSON.

---

## `mb_univariate.R`

### When to Use
- Run on the preprocessed matrix to obtain per-feature `log2fc`, test statistics, raw `pvalue`, and Benjamini-Hochberg `padj`.
- **Scale honesty**: pass `--logged true` (default) for `log2`-transformed intensities (or `--log_base 10` for `log10`), and `--logged false` for linear intensities so `log2fc` is computed accurately.
- Pass `--pair_col subject_id` for paired designs, or `--covariates batch,age,sex` for `limma` empirical Bayes covariate-adjusted modeling.

### How to Use
```bash
# Two-group comparison (log2-preprocessed matrix)
Rscript ./scripts/mb_univariate.R \
  --input results/preprocess/preprocessed_matrix.tsv \
  --metadata data/samples.tsv \
  --group_col group --case Disease --control Control \
  --test limma --logged true --fdr 0.05 --lfc_cutoff 1.0 \
  --output_dir results/univariate
```
Verify `n_significant_fdr`, `n_up`, `n_down`, `univariate_results.tsv`, and `volcano_plot.png`.

---

## `mb_plot.R`

### When to Use
- Visualize sample clustering and expression patterns across the top variable features or top differential features (`--univariate_table`).

### How to Use
```bash
Rscript ./scripts/mb_plot.R \
  --input results/preprocess/preprocessed_matrix.tsv \
  --metadata data/samples.tsv \
  --group_col group \
  --univariate_table results/univariate/univariate_results.tsv \
  --top_n 50 \
  --output_dir results/plots
```
Verify `feature_heatmap.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Overfit PLS-DA / OPLS-DA (`R2Y > 0.9` but `Q2 < 0.2` or `perm_p_q2 > 0.05`)**: High `R2Y` alone is meaningless in high-dimensional metabolomics (`p >> n`). Do not claim group separation or report VIP > 1 features as validated biomarkers when `Q2` is low or permutation `pQ2 >= 0.05`; report the model as non-predictive and rely on univariate FDR results.
- **Wrong `--logged` flag**: Passing `--logged false` on a `log2`-transformed matrix computes `log2(mean_case / mean_ctrl)` on log values, producing distorted fold changes. Always match `--logged` to `mb_preprocess.R` output.
- **QC samples accidentally treated as a biological group**: If QC sample labels are non-standard (e.g. `Pool_Mix`), pass `--qc_label Pool_Mix` so QCs are excluded from supervised models and univariate tests.
