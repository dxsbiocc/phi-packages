# Changelog

## 0.1.0

- Initial Phase 1 release bridging `imaging-data-commons` whole-slide images with `spatial-transcriptomics` (`.h5ad` / `obsm["spatial"]`) via pure-Python MIT/BSD prebuilt wheels (`plugin:computational-pathology`).
- Added `pathology-ingest-qc` skill (`path_idc_manifest`, `path_inspect_slide`, `path_tile_qc`) with DICOM/TIFF MPP & integer-downsample validation and PHI tag auditing.
- Added `pathology-spatial-bridge` skill (`path_register_coords`, `path_tile_aggregate`, `path_to_anndata`) with Umeyama rigid/similarity and least-squares affine registration, LOOCV residual QC, radius/kNN spot aggregation, and `spatial-transcriptomics`-compatible `.h5ad` export.
- Paired with containerized Nextflow module `local/modules/wsi_tiling`.
