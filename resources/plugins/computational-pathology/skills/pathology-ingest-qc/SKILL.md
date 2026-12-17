---
name: pathology-ingest-qc
description: >-
  Ingest, inspect, and quality-control whole-slide pathology images (DICOM Slide
  Microscopy from NCI Imaging Data Commons, OME-TIFF, pyramidal TIFF/SVS): build
  standardized slidesheets (`path_idc_manifest`), audit pyramid levels, physical
  microns-per-pixel (MPP), integer downsample safety, and DICOM PHI tags
  (`path_inspect_slide`), and filter WSI tile tables by tissue coverage,
  sharpness, and stain drift (`path_tile_qc`).
license: MIT
metadata:
  version: "0.1.0"
phi:
  environment: plugin:computational-pathology
  tools: ./tools.yaml
  attachTo:
    - ComputationalPathology
---

# Role & Scope

Prepare and audit whole-slide pathology inputs on CPU before or after running the containerized `local/modules/wsi_tiling` Nextflow wrapper. Full parameter specs live in [tools.yaml](tools.yaml).

**Research-Use Disclaimer**: These tools are strictly for computational research. Do not use outputs for clinical diagnosis, tumor grading/staging, or patient treatment decisions.

# Tools

| Tool | Purpose |
| --- | --- |
| `path_idc_manifest.py` | Build a validated `slidesheet.csv` from an IDC download directory and optional IDC metadata CSV/TSV |
| `path_inspect_slide.py` | Inspect DICOM-SM / OME-TIFF / pyramidal TIFF headers for levels, MPP, integer downsamples, and PHI tags |
| `path_tile_qc.py` | Apply tissue-coverage, blank-fraction, blur, and stain-shift QC gates to `tiles.tsv` / `tiles.parquet` |

## `path_idc_manifest.py`

Run after downloading DICOM-SM series via `imaging-data-commons` (or pointing at local `.svs`/`.ome.tiff`/`.tif`/`.dcm` directories) to produce a clean `slidesheet.csv` for `local/modules/wsi_tiling`.

```bash
python ./scripts/path_idc_manifest.py \
  --input-dir data/idc_downloads \
  --metadata data/idc_series_metadata.csv \
  --output results/slidesheet.csv
```

## `path_inspect_slide.py`

Always run before tiling or coordinate registration. Verifies physical pixel spacing (`mpp_x`, `mpp_y`), checks whether pyramid downsample factors are exact integers (flagging fractional-downsample coordinate shift risk), and audits DICOM headers for unredacted patient identifiers.

```bash
python ./scripts/path_inspect_slide.py \
  --input data/idc_downloads/series_01 \
  --output results/slide_inspect.json
```

## `path_tile_qc.py`

Run on the `tiles.tsv` / `tiles.parquet` produced by `local/modules/wsi_tiling` to filter low-tissue, blurred, or stain-outlier tiles and generate per-slide QC summaries and diagnostic plots.

```bash
python ./scripts/path_tile_qc.py \
  --input results/wsi_tiling/tiles.tsv \
  --output-dir results/tile_qc \
  --min-tissue-frac 0.35 \
  --min-blur-score 15.0
```

# Pitfalls & Safety Guardrails

- **No `.h5path` ingestion**: Never open or pass untrusted PathML `.h5path` files into local scripts; exchange tiles exclusively as `TSV`, `CSV`, or `Parquet`.
- **Fractional downsample trap**: If a slide pyramid contains non-integer downsample levels (e.g., `2.5x`), always tile at `level = 0` or an exact integer level and record `mpp_x`/`mpp_y` explicitly.
- **PHI hygiene**: If `path_inspect_slide` flags unredacted DICOM `PatientName` or `PatientBirthDate` tags, de-identify before exporting downstream tables or `.h5ad` files.
- **Disk preflight**: Before dispatching `local/modules/wsi_tiling` on multi-slide cohorts, verify free disk headroom with `compute-preflight` (`scripts/check_resources.py`).
