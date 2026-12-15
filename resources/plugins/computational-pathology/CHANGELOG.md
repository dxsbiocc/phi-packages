# Changelog

## 0.3.0

- Added `pathology-cohort-mil` skill (`path_slide_pooling`, `path_cohort_mil`) completing the 4-skill architecture: slide-level feature pooling (`summary_stats`, `nuclear_weighted`, `mean_std`) and patient-grouped, leak-free cross-validated cohort modeling (L2 logistic/ridge baseline and tanh-attention MIL with per-tile attention exports and ROC/PR diagnostics).
- Added batch cohort Nextflow workflow wrapper `local/workflows/wsi_pathology_cohort` chaining `WSI_TILING` -> `WSI_STAIN_FEATURES` -> `COHORT_AGGREGATE_SUMMARIES` directly from `slidesheet.csv`.

## 0.2.0

- Added `pathology-morphology-features` skill (`path_extract_tile_features`, `path_spatial_corr`) for Ruifrok-Johnston H&E optical-density stain deconvolution, texture quantification, and spatial pathology-to-transcriptomics correlation with Benjamini-Hochberg FDR control.
- Added companion Nextflow wrapper `local/modules/wsi_stain_features`.

## 0.1.0

- Initial Phase 1 release bridging `imaging-data-commons` whole-slide images with `spatial-transcriptomics` (`.h5ad` / `obsm["spatial"]`) via pure-Python MIT/BSD prebuilt wheels (`plugin:computational-pathology`).
- Added `pathology-ingest-qc` skill (`path_idc_manifest`, `path_inspect_slide`, `path_tile_qc`) with DICOM/TIFF MPP & integer-downsample validation and PHI tag auditing.
- Added `pathology-spatial-bridge` skill (`path_register_coords`, `path_tile_aggregate`, `path_to_anndata`) with Umeyama rigid/similarity and least-squares affine registration, LOOCV residual QC, radius/kNN spot aggregation, and `spatial-transcriptomics`-compatible `.h5ad` export.
- Paired with containerized Nextflow module `local/modules/wsi_tiling`.
