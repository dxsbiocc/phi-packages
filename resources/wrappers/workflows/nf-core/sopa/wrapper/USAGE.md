# nf-core/sopa

## Modes
- Cross-platform spatial segmentation: Provide `input` CSV and set `technology` (`xenium`, `merscope`, `cosmx`, `visium_hd`, `phenocycler`, `macsima`, `molecular_cartography`).
- Patch-based scalable segmentation: Tune `patch_width_pixel`, `patch_overlap_pixel`, and `image_scale` for Cellpose/Baysor/ProSeg.

## Built-in Flags
- Converts raw spatial vendor outputs into SpatialData (`.zarr`), runs tiled cell segmentation, transcript/channel aggregation, and builds interactive Explorer/HTML reports.
- Outputs unified `.zarr` SpatialData stores and cell-by-gene AnnData tables in `outdir`.

## Common Pitfalls
- `technology` must exactly match the raw vendor directory structure in `input`.
- For Visium HD, set `visium_hd_imread_page` or `spaceranger_reference`/`spaceranger_probeset` as needed.
- Large whole-tissue stains require sufficient `patch_overlap_pixel` (> cell diameter in pixels) to avoid split boundary cells.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM (and GPU if using Cellpose deep-learning segmentation).
