# Computational Pathology (`computational-pathology`)

Lightweight pure-Python computational pathology ingestion, slide/tile QC, physical-coordinate registration, and AnnData bridge plugin (`toolPrefix: path`) connecting **NCI Imaging Data Commons (IDC)** whole-slide images with **`spatial-transcriptomics`** (`st_*`) downstream analysis.

## Architecture

- **Upstream data discovery**: Use the `imaging-data-commons` MCP connector and skill to query and download DICOM Slide Microscopy (`SM`) whole-slide images and clinical metadata.
- **Heavy containerized tiling & stain normalization**: Run `local/modules/wsi_tiling` via Nextflow to keep OpenSlide/Bio-Formats/GPU/GPL-2.0 dependencies isolated outside the local Python environment. Outputs are exchanged strictly as tabular `TSV`/`Parquet` + `JSON` (never untrusted `.h5path` files).
- **Local CPU plugin (`path_*`)**:
  - `pathology-ingest-qc`: `path_idc_manifest`, `path_inspect_slide`, `path_tile_qc`
  - `pathology-spatial-bridge`: `path_register_coords`, `path_tile_aggregate`, `path_to_anndata`
- **Downstream spatial multi-omics**: Feed the resulting `.h5ad` (with `obsm["spatial"]` in microns and `uns["spatial"]["pathology_provenance"]`) directly into `spatial-transcriptomics` (`st_*`).

## Research-Use Disclaimer

All tools in this plugin are intended strictly for **computational research** and are **not** cleared or validated as medical devices or clinical decision-support software. Never use outputs to diagnose, grade, stage, or treat patients.
- `pathology-morphology-features` (`path_extract_tile_features`, `path_spatial_corr`): Ruifrok-Johnston H&E stain deconvolution, nuclear/stroma proxies, texture metrics, and spatial pathology-to-transcriptomics correlation with BH FDR.
- Companion Nextflow wrappers: `local/modules/wsi_tiling` and `local/modules/wsi_stain_features`.
