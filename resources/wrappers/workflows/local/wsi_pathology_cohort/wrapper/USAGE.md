# WSI Pathology Cohort Tiling & Stain Features Pipeline

## Modes
- Cohort tiling & QC: Provide `slidesheet` CSV to tile whole-slide images at `tile_size_px`, `stride_px`, and `mpp` or pyramid `level`.
- Stain normalization: Enable `stain_norm` (e.g. Macenko/Reinhard) when harmonizing multi-center H&E cohorts.

## Built-in Flags
- Filters background glass tiles using `min_tissue_frac` and `hematoxylin_threshold` before exporting tile coordinates and QC thumbnails.
- Writes per-slide tile manifests and cohort summary tables into `outdir`.

## Common Pitfalls
- Specify either `mpp` (microns per pixel) or explicit pyramid `level` consistently across slides with mixed scanner magnifications.
- Very low `min_tissue_frac` produces tens of thousands of empty background tiles and bloats disk I/O.
- Slide paths in `slidesheet` must be accessible on the compute node (absolute paths recommended).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- OpenSlide WSI decoding is I/O-intensive; stage SVS/NDPI slides on fast local or parallel storage.
