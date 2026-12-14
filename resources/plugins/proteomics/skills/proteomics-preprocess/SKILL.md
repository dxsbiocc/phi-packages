---
name: proteomics-preprocess
description: >-
  Audit MS proteomics/PTM matrices (MaxQuant, DIA-NN, FragPipe, Spectronaut,
  generic), roll up peptide/precursor tables to log2 protein abundances
  (rrollup, top3, median, sum with unique_only or razor assignment), filter
  contaminants/decoys, log2-transform, normalize (median/quantile), impute
  missing values (Perseus-style MinProb MNAR or kNN MAR), apply ComBat batch
  correction, and generate QC/PCA diagnostics.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Proteomics
---

# Role & Scope

Inspect, roll up, filter, normalize, impute, and batch-correct quantitative MS proteomics and PTM matrices before differential abundance or network modeling. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/diagnostic steps (e.g. `prot_inspect.py`) directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (custom contaminant rules, instrument-specific column parsing, custom batch covariates) or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `prot_inspect.py` | Audit export format, contaminants/decoys, raw vs log2 scale, missingness & batch-condition collinearity | [Usage](#prot_inspectpy) |
| `prot_rollup.py` | Aggregate peptide/precursor intensities to log2 protein abundances (`rrollup`/`top3`/`median`/`sum`) | [Usage](#prot_rolluppy) |
| `prot_qc_impute.py` | Contaminant filtering, log2 transform, valid-value filter, median/quantile norm, MinProb/kNN impute, ComBat & QC/PCA | [Usage](#prot_qc_imputepy) |

---

## `prot_inspect.py`

### When to Use
- Always run first on unfamiliar protein-group, peptide, or PTM tables to detect export format (`maxquant`, `diann`, `fragpipe`, `generic`), contaminant/reverse rows, intensity scale (`raw_intensity` vs `log2_intensity`), per-sample missingness, sample alignment with metadata, replicate counts, and batch-condition collinearity.

### How to Use
```bash
python ./scripts/prot_inspect.py \
  --input data/proteinGroups.txt \
  --metadata data/metadata.tsv \
  --group_col condition \
  --batch_col batch
```
Check `detected_format`, `contaminant_or_decoy_rows`, `scale.scale`, `overall_missing_fraction`, `design.matched_samples`, and `design.batch_collinearity.confounded` in stdout JSON.

---

## `prot_rollup.py`

### When to Use
- Starting from a peptide or precursor intensity matrix (DIA-NN `pr_matrix.tsv`, MaxQuant `peptides.txt`, FragPipe `combined_peptide.tsv`, or generic peptide table) that needs aggregation to protein-level log2 abundances before `prot_qc_impute.py` or `prot_de.py`.
- Supports `unique_only` (default, drops shared peptides) or Occam's `razor` shared-peptide assignment, and `rrollup` (reference-scaled log2 rollup, default), `top3` (Hi3), `median`, or linear `sum`.

### How to Use
```bash
python ./scripts/prot_rollup.py \
  --input data/pr_matrix.tsv \
  --method rrollup \
  --shared_peptides unique_only \
  --min_peptides 2 \
  --output_dir results/rollup
```
Verify `n_contaminants_removed`, `n_shared_peptides_dropped`, `n_proteins_quantified`, `protein_matrix`, and `rollup-peptide-counts.png`.

---

## `prot_qc_impute.py`

### When to Use
- Run on protein-group or PTM matrices (raw linear or already log2) to remove contaminants/decoys, deduplicate IDs, log2-transform if raw, filter by valid-value fraction (`in_at_least_one_group` recommended when metadata is present), normalize (`median` default or `quantile`), impute (`minprob` for MNAR LFQ/DIA, `knn` for MAR TMT, or `none`), optionally apply parametric Empirical Bayes ComBat (`--batch_col`), and export sample QC & PCA plots.

### How to Use
```bash
python ./scripts/prot_qc_impute.py \
  --input data/proteinGroups.txt \
  --metadata data/metadata.tsv \
  --group_col condition \
  --min_valid_frac 0.5 \
  --filter_mode in_at_least_one_group \
  --normalization median \
  --imputation minprob \
  --output_dir results/qc
```
Verify `n_contaminants_removed`, `n_features_kept`, `log2_transformed`, `batch_correction`, `processed_matrix`, `sample_qc.tsv`, and the 3 QC figures (`qc-missingness.png`, `qc-intensity-boxplot.png`, `qc-pca.png`).

---

# Pitfalls & Troubleshooting

- **Confounded batch and condition**: If `prot_inspect.py` flags `batch_collinearity.confounded: true`, do **not** run ComBat (`--batch_col`); batch and biological condition cannot be separated without confounding.
- **Global vs group-aware filtering**: In condition-specific signaling or knockout studies, proteins absent in one group have 50% overall missingness; keep `--filter_mode in_at_least_one_group` so true on/off proteins are preserved.
- **Imputation mismatch**: Avoid `minprob` on TMT matrices with random MAR dropouts (use `--imputation knn`), and avoid `knn` on sparse LFQ/DIA matrices where missingness is abundance-dependent MNAR (use `--imputation minprob`).
