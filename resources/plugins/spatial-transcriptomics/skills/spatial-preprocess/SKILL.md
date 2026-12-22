---
name: spatial-preprocess
description: >-
  Multi-platform spatial transcriptomics ingestion, spatial QC, normalization,
  clustering, UMAP, and Squidpy spatial adjacency graph construction
  (Visium/HD, Stereo-seq .gef/.gem, Xenium, CosMx, MERSCOPE, or .h5ad).
phi:
  environment: plugin:spatial-transcriptomics
  tools: ./tools.yaml
  attachTo:
    - SpatialTranscriptomics
---

# Role & Scope

Ingest multi-platform spatial datasets, filter low-quality spots/cells, build normalized expression embeddings, and construct the Squidpy spatial neighbor graph. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Upstream raw-data segmentation handoff**: For raw image/transcript spatial omics inputs (Xenium, MERSCOPE, CosMx, Visium HD with Space Ranger, Molecular Cartography, MACSima, PhenoCycler, Hyperion, or OME-TIFF) that require cell segmentation and SpatialData aggregation first, run the vendored `nf-core/workflows/sopa` (v1.0.2) Nextflow wrapper (`Cellpose` / `StarDist` / `Proseg` / `Baysor` / `ComSeg`, keeping `use_scanpy_preprocessing: false` so raw counts are preserved), then pass its published `<outdir>/<sample>.explorer/adata.h5ad` directly into `st_inspect.py` (note: `<outdir>/<sample>.zarr` is the companion SpatialData Zarr archive for direct Python `spatialdata` inspection and is not consumed directly by `st_inspect.py`).

**Workspace rule**: Run standard preprocessing steps directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom platform parsers, tissue ROI cropping, custom spatial graph radii) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` (and `../../lib/readers/` if needed) into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `st_inspect.py` | Sniff platform (Visium/HD, Stereo-seq, Xenium/CosMx/MERSCOPE, `.h5ad`), coordinates & shape | [Usage](#st_inspectpy) |
| `st_qc.py` | Compute spatial QC metrics, filter spots/cells & genes, and plot spatial QC maps | [Usage](#st_qcpy) |
| `st_preprocess.py` | Normalize + `log1p` (`lognorm`), HVG, PCA, Leiden, UMAP & Squidpy `spatial_neighbors` | [Usage](#st_preprocesspy) |

---

## `st_inspect.py`

### When to Use
- Always run first to identify platform, capture unit, `has_spatial_coords`, and species (`^MT-` vs `^mt-`), and optionally save a standardized `.h5ad`.
- For Stereo-seq `.gef`/`.gem`, explicitly pass `--bin_size 50` (tissue domains) or `--cellbin` (SAW segmented cells).

### How to Use
```bash
python ./scripts/st_inspect.py \
  --input data/visium_sample \
  --output results/00_spatial_raw.h5ad \
  --platform auto
```
Verify `platform`, `n_obs`, `n_genes`, and `has_spatial_coords` in stdout JSON.

---

## `st_qc.py`

### When to Use
- Filter low-count spots/cells and sparse genes while plotting spatial QC maps (`spatial_qc_counts.png`, `spatial_qc_mt.png`) to ensure filtering removes low-quality border/empty spots rather than coherent anatomical regions.
- Targeted imaging panels (Xenium/CosMx/MERSCOPE) often have fewer genes and no MT genes — lower `--min_counts`/`--min_genes` accordingly.

### How to Use
```bash
python ./scripts/st_qc.py \
  --input results/00_spatial_raw.h5ad \
  --output results/01_spatial_qc.h5ad \
  --output_dir results/qc \
  --min_counts 100 --min_genes 50 --mt_max 25 --min_cells 3
```
Verify `kept_fraction`, `removed_by_criterion`, and spatial QC maps.

---

## `st_preprocess.py`

### When to Use
- Normalize counts (`layers["lognorm"]` snapshot preserved), select HVGs, run PCA, Leiden clustering, UMAP, and build the Squidpy spatial adjacency graph (`--spatial_neighbors 6` for Visium hex grid).

### How to Use
```bash
python ./scripts/st_preprocess.py \
  --input results/01_spatial_qc.h5ad \
  --output results/02_spatial_clustered.h5ad \
  --output_dir results/preprocess \
  --n_top_genes 2000 --n_pcs 30 --spatial_neighbors 6 \
  --resolutions 0.4 --resolutions 0.8
```
Verify `has_spatial_graph`, `spatial_umap_clusters.png`, and `spatial_map_clusters.png`.
