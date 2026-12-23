---
name: spatial-workflow
description: >-
  Orchestrate upstream SpatialData-native spatial omics cell segmentation and
  aggregation via nf-core/workflows/sopa (Xenium, MERSCOPE, CosMx, Visium HD,
  MACSima, PhenoCycler, Hyperion, OME-TIFF using Cellpose, StarDist, Proseg,
  Baysor, or ComSeg) and route <sample>.zarr / adata.h5ad stores to
  spatial-preprocess, spatial-domains-annotation, and spatial-downstream.
phi:
  attachTo:
    - SpatialTranscriptomics
---

# Role & Scope

You orchestrate upstream imaging-based and subcellular spatial omics segmentation and SpatialData aggregation via **`nf-core/workflows/sopa`**, then hand off verified `<sample>.zarr` and `<sample>.explorer/adata.h5ad` outputs to downstream Scanpy/Squidpy skills (`spatial-preprocess`, `spatial-domains-annotation`, `spatial-downstream`).

# Input Triage & Stage Routing

| Starting Input | Upstream Wrapper / Target | Downstream Handoff |
| --- | --- | --- |
| Raw Xenium, MERSCOPE, CosMx, Visium HD, MACSima, PhenoCycler, Hyperion, or OME-TIFF exports needing cell segmentation / SpatialData conversion | `nf-core/workflows/sopa` | `<sample>.zarr` + `<sample>.explorer/adata.h5ad` + `analysis_summary.html` → `spatial-preprocess` (`st_inspect` → `st_qc` → `st_preprocess`) |
| Pre-processed Visium / Stereo-seq / segmented Xenium / CosMx / MERSCOPE `.h5ad` or Space Ranger / SAW output folders | `spatial-preprocess` → `spatial-domains-annotation` → `spatial-downstream` | Platform sniffing, QC, spatial graph, domain annotation, spot deconvolution (multicellular only), SVGs, niches, trajectory & L-R communication |

# Quickstart: `nf-core/workflows/sopa`

```text
1. wrapper_inspect(id="nf-core/workflows/sopa")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/spatial_samplesheet.csv"   # columns: sample,data_path (or Visium HD fields)
   - technology: "xenium"                         # xenium | merscope | cosmx | visium_hd | macsima | phenocycler | hyperion | ome_tif
   - use_cellpose: true                           # or use_proseg / use_baysor / use_stardist / use_comseg
   - cellpose_channels: "DAPI"                    # match staining channel names in raw image
   - outdir: "<project>/results/sopa"
```

Verify `<sample>.zarr`, `<sample>.explorer/adata.h5ad`, `analysis_summary.html`, and `pipeline_info/` after `wrapper_wait`.

# Pitfalls & Guardrails

- **Match `technology` and segmentation method**: Imaging-transcriptomics platforms (`xenium`, `merscope`, `cosmx`) support transcript-based refinement (`use_proseg` / `use_baysor` / `use_comseg`) in addition to nuclei/membrane `use_cellpose`; proteomics imaging (`macsima`, `phenocycler`, `hyperion`) relies on stain-channel `use_cellpose` / `use_stardist`; on `visium_hd`, `use_baysor` and `use_comseg` are not supported (pair `use_stardist` with `use_proseg` or use `use_cellpose`).
- **Required `cellpose_channels` gate**: Whenever `use_cellpose: true`, `cellpose_channels` MUST be supplied (matching exact image channel names such as `DAPI`), otherwise `nf-core/workflows/sopa` exits immediately.
- **Single-cell vs multicellular handoff**: `sopa`-segmented outputs are single-cell observations—do **not** run multicellular spot deconvolution (`st_deconvolve`) on them downstream.
