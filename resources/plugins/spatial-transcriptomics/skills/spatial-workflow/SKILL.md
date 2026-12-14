---
name: spatial-workflow
description: >-
  Orchestrate upstream spatial transcriptomics data preparation (Space Ranger,
  SAW cellbin/GEF, Xenium/CosMx/MERSCOPE exports, and reference genome
  provisioning) and route spatial matrices or .h5ad objects to
  spatial-preprocess, spatial-domains-annotation, or spatial-downstream.
phi:
  attachTo:
    - SpatialTranscriptomics
---

# Role & Scope

You orchestrate upstream spatial transcriptomics inputs (verifying Space Ranger, BGI SAW, or imaging platform outputs and provisioning reference genomes if needed), then route verified spatial matrices or `.h5ad` objects to the three focused Scanpy/Squidpy skills (`spatial-preprocess`, `spatial-domains-annotation`, `spatial-downstream`).

# Platform Prerequisites & Handoff

| Platform | Expected Upstream Output | Analysis Unit |
| --- | --- | --- |
| **10x Visium** | Space Ranger directory (`filtered_feature_bc_matrix` + `spatial/tissue_positions*.csv`, `scalefactors_json.json`, `tissue_hires_image.png`) or `.h5` | Multicellular spot (~55 µm) |
| **10x Visium HD** | Square bin (`8 µm` / `16 µm`) or segmented cell matrix | Bin or segmented cell |
| **BGI Stereo-seq** | SAW v8 `.gef` (square binN or `cellBin`) or `.gem(.gz)` | Bin (`bin20`≈10 µm, `bin50`≈25 µm) or SAW `cellbin` |
| **10x Xenium / CosMx / MERSCOPE** | Vendor cell-by-gene matrix + cell centroid metadata | Segmented single cell (targeted panel) |

Raw FASTQ alignment, fiducial image registration, and cell segmentation (Space Ranger, SAW `cellCut`, Xenium Onboard Analysis) run upstream outside this plugin.

## Downstream Routing

Once spatial outputs or `.h5ad` files exist, hand off with exact file paths, platform type, Stereo-seq bin choice (`--bin_size` vs `--cellbin`), and species (`^MT-` vs `^mt-`):

- **Multi-platform ingestion, spatial QC & filtering, normalization/PCA/UMAP/Leiden & Squidpy spatial graph** → `spatial-preprocess`
- **Domain/cluster markers, marker-panel/curated annotation & NNLS spot deconvolution** → `spatial-domains-annotation`
- **Moran's I SVGs, neighborhood enrichment, spatial niches & replicate DA, spatial PAGA/DPT trajectory & niche-stratified L-R communication** → `spatial-downstream`
