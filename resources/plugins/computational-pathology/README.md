# Computational Pathology (`computational-pathology`)

Lightweight pure-Python computational pathology ingestion, slide/tile QC, H&E stain deconvolution, physical-coordinate registration, spatial AnnData bridging, and patient-grouped cohort MIL plugin (`toolPrefix: path`) connecting **NCI Imaging Data Commons (IDC)** whole-slide images with **`spatial-transcriptomics`** (`st_*`) and cohort-level translational modeling.

## Architecture

- **Upstream data discovery**: Use the `imaging-data-commons` MCP connector and skill to query and download DICOM Slide Microscopy (`SM`) whole-slide images and clinical metadata.
- **Heavy containerized tiling, stain features & batch cohort orchestration**: Run `local/modules/wsi-tiling`, `local/modules/wsi-stain-features`, or the batch cohort workflow `local/workflows/wsi-pathology-cohort` via Nextflow to keep OpenSlide/Bio-Formats/GPU/GPL-2.0 dependencies isolated outside the local Python environment. Outputs are exchanged strictly as tabular `TSV`/`Parquet` + `NPZ` + `JSON` (never untrusted `.h5path` files).
- **Local CPU plugin (`path_*`, 5 skills / 10 tools)**:
  - `pathology-workflow`: upstream Nextflow wrapper orchestration (`local/workflows/wsi-pathology-cohort`, `local/modules/wsi-tiling`, `local/modules/wsi-stain-features`)
  - `pathology-ingest-qc`: `path_idc_manifest`, `path_inspect_slide`, `path_tile_qc`
  - `pathology-morphology-features`: `path_extract_tile_features`, `path_spatial_corr`
  - `pathology-spatial-bridge`: `path_register_coords`, `path_tile_aggregate`, `path_to_anndata`
  - `pathology-cohort-mil`: `path_slide_pooling`, `path_cohort_mil`
- **Downstream spatial multi-omics**: Feed the resulting `.h5ad` (with `obsm["spatial"]` in microns and `uns["spatial"]["pathology_provenance"]`) directly into `spatial-transcriptomics` (`st_*`).

## Research-Use Disclaimer

All tools in this plugin are intended strictly for **computational research** and are **not** cleared or validated as medical devices or clinical decision-support software. Never use outputs to diagnose, grade, stage, or treat patients.
