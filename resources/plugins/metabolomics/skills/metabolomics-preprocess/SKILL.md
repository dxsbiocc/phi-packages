---
name: metabolomics-preprocess
description: >-
  Raw LC-MS mzML/mzXML/CDF peak picking & alignment (xcms + MsExperiment),
  feature-table inspection (xcms/MZmine/MS-DIAL/MetaboAnalyst), pooled-QC RSD &
  blank filtering, QC-RLSC LOESS injection-order drift correction, and
  fixed-order imputation, normalization (PQN/TIC/median/IS), and log/glog
  transformation. Use when preparing raw MS files or quantified feature tables
  before statistical modeling.
phi:
  environment: plugin:metabolomics
  tools: ./tools.yaml
  attachTo:
    - Metabolomics
---

# Role & Scope

Prepare, audit, QC-filter, drift-correct, and normalize untargeted LC-MS metabolomics and lipidomics data before statistical modeling or annotation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/diagnostic steps (e.g. `mb_inspect.R`) directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (instrument-specific `CentWaveParam` tuning, custom sample/QC parsing, custom batch grouping) or standalone reproducible project scripts, copy the script + `../../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mb_xcms.R` | Raw centroided `mzML`/`mzXML`/`CDF` peak picking, RT alignment, grouping & gap-filling (`xcms`) | [Usage](#mb_xcmsr) |
| `mb_inspect.R` | Audit feature tables, metadata, QC/blank samples, missingness, RT units & auxiliary files | [Usage](#mb_inspectr) |
| `mb_qc.R` | Filter features by pooled-QC RSD (`<= 30%`), detection rate (`>= 80%`) & blank fold-change | [Usage](#mb_qcr) |
| `mb_drift_correct.R` | QC-RLSC robust LOESS injection-order drift correction (single- or multi-batch) | [Usage](#mb_drift_correctr) |
| `mb_preprocess.R` | Fixed-order signal conditioning: Impute → Normalize (`PQN`/`TIC`/`median`/`IS`) → Transform (`log2`/`log10`/`glog`) | [Usage](#mb_preprocessr) |

---

## `mb_xcms.R`

### When to Use
- Inputs are centroided open-format LC-MS files (`.mzML`, `.mzXML`, `.cdf`) requiring chromatographic peak detection, retention time alignment, correspondence, and gap-filling via `MsExperiment` + `xcms`.
- If you only have vendor files (`.raw`, `.wiff`, `.d`), convert them to centroided `mzML` with ProteoWizard `msconvert` first.

### How to Use
```bash
Rscript ./scripts/mb_xcms.R \
  --mzml_dir data/mzml \
  --metadata data/samples.tsv \
  --group_col group \
  --peak_method centwave --ppm 15 --peakwidth_min 5 --peakwidth_max 30 \
  --rt_align obiwarp --bw 5 --min_fraction 0.5 --fill_peaks true \
  --output_dir results/xcms
```
Verify `feature_table.tsv`, `feature_definitions.tsv`, `xcms_object.rds`, and (when MS2 scans are present) `ms2_spectra.mgf` in stdout JSON.

---

## `mb_inspect.R`

### When to Use
- Always run first on unfamiliar feature tables or project directories to detect vendor format (`metaboigniter`, `xcms`, `mzmine`, `msdial`, `metaboanalyst`, `generic`), sample alignment, QC/blank counts, RT unit (`seconds` vs `minutes`), missingness (`NA` + `0`), and whether intensities are already log-transformed.
- **Upstream OpenMS Nextflow pipeline (`nf-core/workflows/metaboigniter` v2.1.0)**: When scaling raw `mzML` processing across large cohorts, requiring OpenMS targeted gap-filling (`requantification: true`, enabled by default), or running MS2Query/SIRIUS identification (`identification: true`), run `nf-core/workflows/metaboigniter` (`samplesheet.csv`: `sample,type,level,msfile` with `level` in `MS1|MS2|MS12`; run positive and negative ionization polarities separately, set `skip_centroiding: false` for profile-mode `.mzML`, and note `run_sirius: true` requires a valid SIRIUS account/license) first and pass `TABLE_OUTPUT/output_quantification_*.tsv` (or `*_gapfilled.tsv`) directly to `mb_inspect.R`. `read_feature_table` natively recognizes `metaboigniter` columns (`id`, `RT`, `mz`, `charge`, `quality`, `adduct`, `feature_ids`) and strips `.mzML`/`.featureXML` suffixes from sample columns.

### How to Use
```bash
Rscript ./scripts/mb_inspect.R \
  --feature_table results/xcms/feature_table.tsv \
  --metadata data/samples.tsv \
  --group_col group
```
Verify sample alignment, `n_qc_samples`, `likely_logged`, and `rt_unit` in stdout JSON.

---

## `mb_qc.R`

### When to Use
- Run on **linear** (unlogged) feature intensities after `mb_inspect.R` (and after `mb_drift_correct.R` if severe run-order drift is present) to remove noisy or unreliably detected features.
- Default thresholds follow metabolomics convention: pooled-QC RSD `<= 0.30` (30%), biological detection rate `>= 0.80` (evaluated per biological group by default so condition-specific metabolites are retained), and `blank_fold >= 3.0` when blanks exist.
- Fails explicitly when `< 2` pooled QC samples exist unless `--require_qc false` is passed.

### How to Use
```bash
Rscript ./scripts/mb_qc.R \
  --input results/xcms/feature_table.tsv \
  --metadata data/samples.tsv \
  --group_col group --qc_label QC --blank_label Blank \
  --max_qc_rsd 0.30 --min_detection 0.80 --blank_fold 3.0 \
  --output_dir results/qc
```
Verify `n_features_retained`, `median_qc_rsd_before`, `median_qc_rsd_after`, and `qc_rsd_distribution.png`.

---

## `mb_drift_correct.R`

### When to Use
- Run on **linear** intensities when pooled QC injections drift systematically over injection order (common in long LC-MS runs or multi-batch cohorts).
- Requires `--metadata` with a numeric `--order_col` (injection sequence) and at least 3 pooled QC injections. Pass `--batch_col` when spanning multiple analytical batches.

### How to Use
```bash
Rscript ./scripts/mb_drift_correct.R \
  --input results/xcms/feature_table.tsv \
  --metadata data/samples.tsv \
  --group_col group --order_col injection_order --qc_label QC \
  --span 0.75 --degree 1 \
  --output_dir results/drift
```
Verify `median_qc_rsd_before` vs `median_qc_rsd_after` and `n_features_rescued_30pct` in stdout JSON before proceeding to `mb_qc.R`.

---

## `mb_preprocess.R`

### When to Use
- Run on QC-filtered **linear** intensities to produce the normalized, variance-stabilized matrix for `metabolomics-stats` (`mb_multivariate.R`, `mb_univariate.R`, `mb_plot.R`).
- Executes in fixed order: **Impute** (`NA` and `<= 0` treated as missing) → **Normalize** (`pqn` default; or `tic`, `median`, `is`, `none`) → **Transform** (`log2` default; or `log10`, `glog`, `none`).
- Refuses `log2`/`log10` if any `NA` or `<= 0` remains after imputation.

### How to Use
```bash
Rscript ./scripts/mb_preprocess.R \
  --input results/qc/qc_filtered_matrix.tsv \
  --metadata data/samples.tsv \
  --impute half_min --normalize pqn --transform log2 \
  --output_dir results/preprocess
```
Record `is_logged` and `value_semantics` from stdout JSON and pass `--logged true` to `mb_univariate.R` when log-transformed.

---

# Pitfalls & Troubleshooting

- **Profile-mode `mzML` passed to `centWave`**: `CentWaveParam` requires centroided spectra; profile-mode data causes massive false peaks or excessive runtime. Re-convert raw vendor files with `msconvert --filter "peakPicking true 1-"`.
- **Double log-transformation**: Never run `mb_preprocess.R --transform log2` on a table that `mb_inspect.R` already flagged as `likely_logged: true`; set `--transform none` instead.
- **Drift correction after log transform**: Always run `mb_drift_correct.R` on **linear** intensities before `mb_preprocess.R` log transformation, because QC-RLSC is a multiplicative ratio correction (`y / trend * median_qc`).
- **Missing pooled QC samples**: If a public dataset has no pooled QC samples, do not fabricate QCs; pass `--require_qc false` to `mb_qc.R` (detection-rate filtering only) and report the missing-QC limitation explicitly.
