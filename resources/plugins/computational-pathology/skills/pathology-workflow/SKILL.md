---
name: pathology-workflow
description: >-
  Orchestrate upstream whole-slide image (WSI) cohort tiling, stain
  normalization, and morphological feature extraction via Nextflow wrappers
  (local/workflows/wsi-pathology-cohort, local/modules/wsi-tiling,
  local/modules/wsi-stain-features) and route cohort tile tables and manifests
  to pathology-ingest-qc, pathology-morphology-features, pathology-cohort-mil,
  or pathology-spatial-bridge.
phi:
  attachTo:
    - ComputationalPathology
---

# Role & Scope

You orchestrate upstream gigapixel whole-slide image (`.svs`, `.ndpi`, `.mrxs`, `.tif`/`.tiff`) tissue detection, tiling, Macenko/Reinhard stain normalization, and classical/morphology tile feature extraction via Nextflow wrappers, then hand off verified cohort tile tables and manifests to downstream skills (`pathology-ingest-qc`, `pathology-morphology-features`, `pathology-cohort-mil`, `pathology-spatial-bridge`).

# Input Triage & Stage Routing

| Starting Input | Upstream Wrapper / Target | Downstream Handoff |
| --- | --- | --- |
| Multi-slide WSI cohort (`slidesheet.csv` prepared by `pathology-ingest-qc`) | `local/workflows/wsi-pathology-cohort` | `cohort_tile_features.tsv`, `cohort_summary.tsv`, `cohort_manifest.json` → `pathology-morphology-features` & `pathology-cohort-mil` |
| Single-stage WSI tissue masking & patching only | `local/modules/wsi-tiling` | Tile coordinate TSV/Parquet & QC masks → `pathology-ingest-qc` (`path_tile_qc`) |
| Stain normalization & H&E tile feature extraction on pre-tiled patches | `local/modules/wsi-stain-features` | Stain-normalized tile feature tables → `pathology-morphology-features` |
| Pre-extracted foundation-model embeddings (UNI/CONCH/Virchow/CTransPath `.h5`/`.pt`/`.parquet`) | `pathology-cohort-mil` / `pathology-spatial-bridge` | Patient-level MIL / survival modeling (leakage-free patient splits) or Visium/Xenium spatial co-registration |

# Quickstart: `local/workflows/wsi-pathology-cohort`

```text
1. Prepare slidesheet.csv via pathology-ingest-qc (columns: slide_id,file_path plus optional patient_id,mpp).
2. wrapper_inspect(id="local/workflows/wsi-pathology-cohort")
3. wrapper_plan_run / wrapper_run:
   - slidesheet: "<project>/slidesheet.csv"
   - level: 0                                 # exact integer pyramid level to tile (default 0)
   - mpp: 0.5                                 # optional level-0 microns-per-pixel override when absent from slidesheet/headers (0 disables override)
   - tile_size_px: 256
   - stride_px: 256
   - min_tissue_frac: 0.5
   - stain_norm: "reinhard"                   # "none" (default) or "reinhard"
   - outdir: "<project>/results/wsi_cohort"
```

Verify `cohort_tile_features.tsv`, `cohort_summary.tsv`, and `cohort_manifest.json` in `outdir` after `wrapper_wait`.

# Pitfalls & Guardrails

- **Patient-level split integrity**: Record `patient_id` alongside `slide_id` in `slidesheet.csv` from the start so downstream `pathology-cohort-mil` never leaks tiles from the same patient across train/validation/test folds.
- **Pyramid `level` vs `mpp` metadata**: `wsi-pathology-cohort` tiles at the exact integer pyramid `level` (default `0`), while `mpp` only supplies a fallback level-0 microns-per-pixel value when missing from slide headers/slidesheet. Across mixed-vendor cohorts (Aperio `.svs` vs Hamamatsu `.ndpi`), verify each slide's native level-0 MPP via `path_inspect_slide` before combining tile features.
- **Blank/artifact tile rejection**: Inspect `cohort_summary.tsv` tissue fractions and run `pathology-ingest-qc` (`path_tile_qc`) before MIL aggregation to exclude pen marks, blur, and glass background.
