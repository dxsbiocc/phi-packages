# spatial-transcriptomics · 1.0.0

End-to-end pure-Python spatial transcriptomics plugin (`toolPrefix: st`, agent `SpatialTranscriptomics`) running in a dedicated Scanpy/Squidpy/SpatialData/Click uv environment (`plugin:spatial-transcriptomics`, defined in `environments/pyproject.toml`). All 11 analysis scripts use `click` for CLI parsing, support multi-platform readers via `lib/readers/`, and emit structured JSON envelopes with `.phi-artifact.json` sidecars.

## Architecture

- **Plugin environment**: `environments/pyproject.toml` & `environments/uv.lock` (uv, Python 3.14 + `scanpy<1.13`, `squidpy`, `spatialdata`, `spatialdata-io`, `anndata`, `click`, `igraph`, `leidenalg`, `numba`, `omnipath`).
- **Shared Python helpers**: `lib/_common.py` (Click error handling, spatial plotting, JSON/artifact sidecars, BH-FDR) & `lib/readers/` (`visium.py`, `visium_hd.py`, `stereoseq.py`, `imaging.py`).
- **4 Focused Skills**:
  1. **`skills/spatial-workflow/`** — Upstream `nf-core/workflows/sopa` SpatialData segmentation & aggregation orchestration (`<sample>.zarr` / `adata.h5ad`) and stage routing.
  2. **`skills/spatial-preprocess/`** (`tools.yaml`, 3 scripts) — `st_inspect.py`, `st_qc.py` (spatial QC metrics & coordinate maps), `st_preprocess.py` (normalize/log1p + `lognorm`, HVG, PCA, UMAP, Leiden, Squidpy spatial adjacency graph).
  3. **`skills/spatial-domains-annotation/`** (`tools.yaml`, 3 scripts) — `st_markers.py` (domain/cluster markers on unscaled `lognorm`), `st_annotate.py` (marker-panel scoring or explicit mapping), `st_deconvolve.py` (scRNA-referenced NNLS spot deconvolution).
  4. **`skills/spatial-downstream/`** (`tools.yaml`, 5 scripts) — `st_spatial.py` (Moran's I SVGs & Squidpy neighborhood enrichment), `st_niche.py` (spatial niche composition clustering & replicate DA), `st_trajectory.py` (PAGA + spatial DPT pseudotime), `st_communication.py` (global or niche-stratified heteromeric L-R screening), `st_compare.py` (multi-slice / multi-condition spatial differential abundance & expression comparison).
