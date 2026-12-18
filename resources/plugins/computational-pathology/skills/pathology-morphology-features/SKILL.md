---
name: pathology-morphology-features
description: Extract classical H&E Ruifrok-Johnston stain-deconvolution and texture morphology features from WSI tiles, and run multi-modal spatial pathology-to-transcriptomics correlation with Benjamini-Hochberg FDR control.
license: MIT
metadata:
  author: phi-packages
  version: "0.2.0"
phi:
  environment: plugin:computational-pathology
  tools: ./tools.yaml
  attachTo:
    - ComputationalPathology
---

# Pathology Morphology Features & Multi-Modal Spatial Correlation

Use this skill after tile QC (`pathology-ingest-qc`) and spatial alignment (`pathology-spatial-bridge`) to quantify interpretable H&E histological morphology and test associations between tissue morphology and spatial gene expression.

## Workflow

1. **Extract H&E deconvolution & texture features (`path_extract_tile_features`)**:
   - Input: `tiles_qc_passed.tsv` (or `tiles.tsv` from `local/modules/wsi-tiling` with `--save-tiles true`) and optional `--tiles-dir`.
   - Applies Ruifrok & Johnston optical-density color deconvolution (Hematoxylin nuclear proxy, Eosin cytoplasm/stroma proxy, H/E OD ratio, nuclear area fraction) plus grayscale Shannon entropy and gradient energy.
   - Outputs `tile_morphology_features.tsv`, z-scored `tile_morphology_embeddings.npz` (ready for `path_tile_aggregate --embeddings-npz`), and `morphology_feature_summary.png`.

2. **Test spatial pathology × gene expression associations (`path_spatial_corr`)**:
   - Input: either an enriched spatial `.h5ad` (containing `obsm["X_pathology"]`) or paired spot-level `--pathology` + `--expression` tables.
   - Computes Spearman (default) or Pearson correlations with Benjamini-Hochberg FDR (`q_value`) across user-specified genes or top-variable genes, emitting `pathology_gene_correlations.tsv` and `pathology_spatial_corr_heatmap.png`.

## Guardrails

- Optical-density stain deconvolution assumes standard brightfield H&E images; do not apply H&E basis vectors to fluorescence, IHC-DAB, or radiology images without noting the mismatch.
- Always report FDR-adjusted `q_value` and matched spot count `n_spots` alongside correlation coefficients; spatial autocorrelation can inflate nominal p-values, so treat findings as hypothesis-generating.
- All outputs are research-only and must not be used for clinical diagnosis, grading, or treatment decisions.
