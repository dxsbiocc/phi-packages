# Changelog — proteomics

## 2.0.0 (2026-12-15)

- Migrated all proteomics scripts to the unified R 4.5 + Bioconductor 3.22 (`phi-r`) environment (`environments/r.yaml` and `environments/environment.yml`).
- Added thermal proteome profiling melt-curve stability analysis (`prot_tpp_stability`).

## 1.0.0 (2026-12-14)

- Refactor `proteomics` into the standard 4-skill architecture matching `single-cell`, `spatial-transcriptomics`, and `metabolomics`:
  - `proteomics-workflow`: lightweight orchestrator skill (input triage, stage routing, scope boundaries, and analysis playbook; no scripts or environment declaration).
  - `proteomics-preprocess`: `prot_inspect`, `prot_rollup`, `prot_qc_impute` with `tools.yaml` and output JSON schemas.
  - `proteomics-de-ptm`: `prot_de`, `prot_ptm` with `tools.yaml` and output JSON schemas.
  - `proteomics-enrichment-network`: `prot_fetch_db`, `prot_enrichment`, `prot_network` with `tools.yaml` and output JSON schemas.
- Extract shared utilities into `lib/_common.py` with dual-path import support (`lib/` and sibling workspace copy) and explicit UTF-8 file I/O.
- Bind `agents/Proteomics.md` explicitly to `phi:base@1` and all 4 skills.

## 0.4.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.4.0 (2026-11-29)

- Add `prot_fetch_db`: downloads and SHA-256-caches OmniPath enzyme-substrate PTM tables (`kinase\tsite_id\tsubstrate_gene\tresidue\tmodification` directly compatible with `prot_ptm --kinase_table` KSEA) and MSigDB `2024.1` Hs/Mm GMT files (`hallmark`, `reactome`, `go_bp` for `prot_enrichment --gmt`) into the user project directory.

## 0.3.0 (2026-11-28)

- `prot_qc_impute` 新增 `--batch_col` 与 `--batch_method`（支持参数化经验贝叶斯 **ComBat** 批次校正并保护生物学分组，或每批次中心化）。
- `prot_de` 与 `prot_ptm` 新增 `--covariates`（连续/分类协变量线性调整）与 `--paired_col`（配对样本受试者固定效应），在保留 Smyth 经验贝叶斯方差收缩的同时严格检验设计矩阵满秩性。

## 0.2.2 (2026-11-25)

- Fix pandas 3.0 Copy-on-Write read-only NumPy array mutation in `prot_qc_impute` (`minprob_impute`).

## 0.2.1 (2026-11-24)

- Add contract-1.0.0 `.phi-artifact.json` descriptors and `artifacts` lists across all file-producing tools (`prot_rollup`, `prot_qc_impute`, `prot_de`, `prot_ptm`, `prot_enrichment`, `prot_network`).
- Add `scientificContext` annotations (`log_transformed` + `sampleIds` on `prot_rollup` and `prot_qc_impute`; `de_stats` on `prot_de` and `prot_ptm`) and update output JSON schemas.

## 0.2.0 (2026-11-24)

- `prot_rollup`: added peptide/precursor-to-protein rollup (`rrollup` reference-scaled log2 rollup, `top3`/Hi3, `median`, `sum`) with `unique_only` vs Occam's `razor` shared-peptide handling, contaminant removal, per-protein peptide counts, and histogram output.

## 0.1.0 (2026-11-24)

Initial release: pure conda-forge downstream quantitative MS proteomics and
PTM/phosphoproteomics plugin (`toolPrefix: prot`).

- `prot_inspect`: format auto-detection (MaxQuant, DIA-NN, FragPipe, generic),
  contaminant/reverse detection, scale inference, missingness profiling, and
  batch-condition design checks.
- `prot_qc_impute`: contaminant removal, log2 transform, group-aware valid-value
  filtering, median/quantile normalization, Perseus-style MinProb (MNAR) and
  kNN (MAR) imputation, plus missingness/boxplot/PCA QC plots.
- `prot_de`: empirical-Bayes moderated t-test (Smyth-style variance shrinkage),
  Welch t-test, and Mann-Whitney U with BH FDR, volcano and MA plots.
- `prot_ptm`: PTM/phosphosite differential analysis with optional total-protein
  normalization (`site_log2 - protein_log2`) and Kinase-Substrate Enrichment
  Analysis (KSEA).
- `prot_enrichment`: offline hypergeometric ORA with explicit detected-proteome
  background universe and deterministic pre-ranked GSEA against GMT files.
- `prot_network`: protein co-abundance correlation network, module extraction,
  hub scoring, and clustered heatmap.
