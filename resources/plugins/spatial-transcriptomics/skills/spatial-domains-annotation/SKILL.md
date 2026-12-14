---
name: spatial-domains-annotation
description: >-
  Spatial domain/cluster marker discovery on unscaled lognorm expression,
  marker-panel or explicit domain annotation, and scRNA-referenced NNLS spot
  deconvolution for multicellular spatial capture platforms (Visium, Stereo-seq).
phi:
  environment: plugin:spatial-transcriptomics
  tools: ./tools.yaml
  attachTo:
    - SpatialTranscriptomics
---

# Role & Scope

Characterize spatial domains by marker genes, assign anatomical or cell-type labels, and deconvolve multicellular spots using a matched scRNA-seq reference. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard steps directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom domain marker panels, custom deconvolution reference filtering, custom spatial pie charts) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `st_markers.py` | Domain/cluster marker genes (`rank_genes_groups`) on unscaled `lognorm` | [Usage](#st_markerspy) |
| `st_annotate.py` | Marker-panel scoring or explicit cluster-to-domain mapping + spatial map | [Usage](#st_annotatepy) |
| `st_deconvolve.py` | Non-Negative Least Squares (NNLS) cell-type deconvolution per spot | [Usage](#st_deconvolvepy) |

---

## `st_markers.py`

### When to Use
- Identify marker genes distinguishing spatial clusters/domains on unscaled `layers["lognorm"]`.

### How to Use
```bash
python ./scripts/st_markers.py \
  --input results/02_spatial_clustered.h5ad \
  --output results/03_markers.h5ad \
  --output_dir results/markers \
  --group_by leiden --method wilcoxon --min_logfc 0.25 --max_padj 0.05
```
Verify `st_markers_all.tsv`, `st_markers_significant.tsv`, and `st_markers_dotplot.png`.

---

## `st_annotate.py`

### When to Use
- Label spatial clusters using a tissue-specific `--marker_panel` (JSON/TSV/CSV) or curated `--mapping` after inspecting domain markers and histology.

### How to Use
```bash
python ./scripts/st_annotate.py \
  --input results/03_markers.h5ad \
  --output results/04_annotated.h5ad \
  --output_dir results/annotate \
  --group_by leiden --label_col domain \
  --mapping "0=Tumor,1=Stroma,2=Immune_Border"
```
Verify `st_annotations.tsv` and `spatial_map_annotated.png` (plus `st_annotation_scores.png` in panel mode).

---

## `st_deconvolve.py`

### When to Use
- Estimate per-spot cell-type composition on **multicellular** capture platforms (10x Visium, Stereo-seq binN) using a matched tissue scRNA-seq reference `.h5ad`.
- Skip on single-cell imaging platforms (Xenium/CosMx/MERSCOPE) or Stereo-seq `cellbin`.

### How to Use
```bash
python ./scripts/st_deconvolve.py \
  --input results/04_annotated.h5ad \
  --reference data/matched_scrna.h5ad \
  --ref_label_col cell_type \
  --output results/05_deconvolved.h5ad \
  --output_dir results/deconvolve --n_top_genes 1000
```
Verify `st_deconvolution_proportions.tsv` and `spatial_dominant_celltype.png`.
