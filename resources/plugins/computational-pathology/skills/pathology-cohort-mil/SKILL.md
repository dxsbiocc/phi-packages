---
name: pathology-cohort-mil
description: Pool tile-level WSI morphology features into slide-level representations and run patient-grouped, leak-free weakly supervised cohort modeling (L2 logistic/ridge baseline and tanh-attention MIL) with ROC/PR evaluation and tile attention exports.
license: MIT
metadata:
  author: phi-packages
  version: "0.3.0"
phi:
  environment: plugin:computational-pathology
  tools: ./tools.yaml
  attachTo:
    - ComputationalPathology
---

# Pathology Cohort Slide Pooling & Leak-Free MIL Baseline

Use this skill after running `local/workflows/wsi-pathology-cohort` (or `path_extract_tile_features` across multiple slides) to aggregate tile-level histology features into slide-level profiles and evaluate cohort-level molecular or clinical associations without patient data leakage.

## Workflow

1. **Aggregate tiles into slide-level profiles (`path_slide_pooling`)**:
   - Input: merged `cohort_tile_features.tsv` (with `slide_id`) or `--tiles-dir` containing per-slide `*.tile_features.tsv` files (and optional `--embeddings-dir` with `<slide_id>*.npz`).
   - Supports `summary_stats` (`mean`, `std`, `q25`, `q50`, `q75`, `q90`), `nuclear_weighted` (weighting tiles by `nuclear_area_frac`), or `mean_std` pooling with a `--min-tiles-per-slide` QC gate.
   - Emits `slide_level_features.tsv` and `cohort_slide_pooling_qc.png`.

2. **Train patient-grouped weakly supervised cohort models (`path_cohort_mil`)**:
   - Input: `--slide-features` (`pooled_linear` mode) or `--tile-features` (`attention_mil` mode) paired with `--labels` containing `slide_id`, `--target-col`, and `--patient-col` (`patient_id`).
   - Enforces **StratifiedGroupKFold / GroupKFold by `patient_id`** so multiple slides from the same patient never split across train and validation folds, with fold-internal standardization to prevent preprocessing leakage.
   - Supports both binary classification (OOF AUROC, AUPRC, balanced accuracy, ROC/PR curves) and continuous regression (OOF Spearman $r$, Pearson $r$, $R^2$, RMSE), plus per-tile attention export (`mil_tile_attention.tsv`) in `attention_mil` mode.

## Guardrails

- **Patient-level leakage prevention**: Always supply a real `patient_id` column in `--labels`; only pass `--allow-slide-as-patient` when you have verified a strict 1-to-1 slide-to-patient mapping.
- **PHI hygiene**: Direct patient identifiers (`PatientName`, `MRN`, `DOB`, `SSN`, etc.) are automatically stripped from any emitted tables.
- **Research-only disclaimer**: Cross-validated cohort models are exploratory research baselines and must never be used for clinical diagnosis, prognosis, or treatment selection.
