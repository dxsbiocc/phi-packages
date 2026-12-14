---
name: scatac-peaks-annotation
description: >-
  Per-cluster MACS3 peak calling, consensus peak matrix construction, cluster
  differentially accessible marker regions (DARs), gene activity matrix
  computation, and scRNA-seq label transfer or curated cell-type annotation in
  Python/SnapATAC2 + Scanpy.
phi:
  environment: plugin:single-cell-atac
  tools: ./tools.yaml
  attachTo:
    - SingleCellAtac
---

# Role & Scope

Call per-cluster open chromatin peaks, identify differentially accessible regions (DARs), compute gene activity scores, and annotate scATAC clusters. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard steps directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom peak merging widths, custom gene-activity windows, custom multi-reference annotation) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `scatac_peaks.py` | Per-cluster MACS3 peak calling, consensus peak merging & cell-by-peak matrix | [Usage](#scatac_peakspy) |
| `scatac_markers.py` | Cluster-specific differentially accessible marker regions (DARs) | [Usage](#scatac_markerspy) |
| `scatac_annotate.py` | Gene activity matrix (`make_gene_matrix`) + scRNA `sc.tl.ingest` transfer or mapping | [Usage](#scatac_annotatepy) |

---

## `scatac_peaks.py`

### When to Use
- After clustering on fragment-backed `.h5ad` objects to discover cell-type-specific open chromatin peaks via MACS3 and build a consensus cell-by-peak `.h5ad` matrix.
- Requires fragment records in `adata.obsm` (skip if starting from an existing peak matrix).

### How to Use
```bash
python ./scripts/scatac_peaks.py \
  --input results/03_integrated.h5ad \
  --output results/04_peaks.h5ad \
  --peak_matrix results/04_peak_matrix.h5ad \
  --output_dir results/peaks \
  --group_by leiden --genome hg38 --qvalue 0.05
```
Verify `n_consensus_peaks` and `consensus_peaks.tsv` in stdout JSON.

---

## `scatac_markers.py`

### When to Use
- Identify differentially accessible regions (DARs) per cluster on a peak or tile `.h5ad` matrix; outputs `scatac_marker_regions.tsv` for downstream `scatac_motif.py`.

### How to Use
```bash
python ./scripts/scatac_markers.py \
  --input results/04_peak_matrix.h5ad \
  --output_dir results/markers \
  --group_by leiden --pvalue 0.05
```
Verify `markers_per_group` and `scatac_marker_regions.tsv` in stdout JSON.

---

## `scatac_annotate.py`

### When to Use
- Compute promoter/gene-body accessibility scores (`--gene_activity_out`), transfer labels from a matched scRNA-seq `.h5ad` (`--rna_reference`), or apply curated cluster labels (`--mapping`).

### How to Use
```bash
# scRNA-seq reference label transfer via gene activity
python ./scripts/scatac_annotate.py \
  --input results/04_peaks.h5ad \
  --output results/05_annotated.h5ad \
  --gene_activity_out results/05_gene_activity.h5ad \
  --output_dir results/annotate \
  --genome hg38 --rna_reference data/pbmc_rna.h5ad --ref_label_col cell_type

# Curated cluster mapping
python ./scripts/scatac_annotate.py \
  --input results/04_peaks.h5ad \
  --output results/05_annotated.h5ad \
  --output_dir results/annotate_final \
  --mapping "0=CD4_T,1=Monocyte,2=B_cell"
```
Verify `cluster_mapping`, `scatac_annotations.tsv`, and `scatac_umap_annotated.png`.
