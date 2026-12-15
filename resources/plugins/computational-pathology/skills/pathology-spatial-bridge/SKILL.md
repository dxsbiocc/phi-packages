---
name: pathology-spatial-bridge
description: >-
  Bridge computational pathology tiles, morphology metrics, and embeddings into
  spatial-transcriptomics workflows: fit and audit 2D rigid/similarity/affine
  coordinate registration with LOOCV error (`path_register_coords`), aggregate
  pathology features onto spatial spots or bins (`path_tile_aggregate`), and
  export or enrich spatial-transcriptomics-compatible AnnData `.h5ad` objects
  (`path_to_anndata`).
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

Align WSI physical micron coordinates to Visium / Visium HD / Xenium / Stereo-seq tissue coordinates, aggregate tile or cell pathology features onto spatial spots, and write `spatial-transcriptomics` (`st_*`)-compatible `.h5ad` objects. Full parameter specs live in [tools.yaml](tools.yaml).

**Research-Use Disclaimer**: These tools are strictly for computational research. Do not use outputs for clinical diagnosis, tumor grading/staging, or patient treatment decisions.

# Tools

| Tool | Purpose |
| --- | --- |
| `path_register_coords.py` | Fit 2D rigid, similarity (Umeyama), or affine registration from landmark pairs, report LOOCV RMSE, and map coordinates |
| `path_tile_aggregate.py` | Aggregate registered tile features or `.npz` embeddings onto spatial transcriptomics spots by radius or kNN |
| `path_to_anndata.py` | Export standalone pathology `.h5ad` or enrich an existing spatial `.h5ad` with `obsm["X_pathology"]` and provenance |

## `path_register_coords.py`

Fit a 3×3 homogeneous transform from matched landmarks (`src_x, src_y, dst_x, dst_y`), audit in-sample and leave-one-out (LOOCV) RMSE, and transform a pathology coordinate table (`x_um`, `y_um`) into the spatial transcriptomics coordinate frame.

```bash
python ./scripts/path_register_coords.py \
  --landmarks data/landmarks.csv \
  --mode similarity \
  --coords-table results/tile_qc/tiles_qc_passed.tsv \
  --output-dir results/registration
```

## `path_tile_aggregate.py`

Map registered tile metrics (or `.npz` embeddings) onto target spatial spots (from a TSV/CSV spot table or an existing `.h5ad` `obsm["spatial"]`) using `radius` or `knn` neighborhoods with `mean`, `gaussian`, or `inverse_distance` weighting.

```bash
python ./scripts/path_tile_aggregate.py \
  --tiles results/registration/registered_coords.tsv \
  --spots data/visium_spots.tsv \
  --output results/spot_pathology_features.tsv \
  --method radius \
  --radius-um 120.0 \
  --weighting gaussian
```

## `path_to_anndata.py`

Export a standalone `.h5ad` (ready for `st_*` spatial graph/domain/niche tools) or enrich an existing spatial transcriptomics `.h5ad` by aligning on `spot_id` / `obs_names` and storing pathology features in `obsm["X_pathology"]` plus `uns["spatial"]["pathology_provenance"]`.

```bash
python ./scripts/path_to_anndata.py \
  --features results/spot_pathology_features.tsv \
  --output results/pathology_spatial.h5ad \
  --mpp 0.50 \
  --level 0
```

# Pitfalls & Safety Guardrails

- **Check LOOCV RMSE before trusting registration**: Three landmarks always yield zero training error for 6-DOF affine transforms; supply `>= 5` well-spread landmarks and check `loocv_rmse` before aggregating features.
- **Keep coordinates in consistent physical units (`um`)**: Never mix level-0 pixels with spatial microns without explicit MPP conversion.
- **PHI column guard**: `path_to_anndata.py` automatically rejects or strips direct patient-identifier columns (`patient_name`, `mrn`, `dob`, `ssn`) before writing `.h5ad`.
