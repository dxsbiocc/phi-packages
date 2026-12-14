---
name: scrnaseq-preprocess
description: >-
  Inspect, QC-filter, normalize, reduce dimensions, batch-integrate, and cluster
  single-cell RNA-seq data in Python/Scanpy (NBIS Labs 01-04): dataset audit,
  MT/Ribo/HB QC + Scrublet doublets + Tirosh cell cycle, log1p/HVG/PCA/UMAP/t-SNE,
  Harmony/ComBat/BBKNN batch integration with k-NN batch entropy, and
  multi-resolution Leiden clustering.
phi:
  environment: plugin:single-cell
  tools: ./tools.yaml
  attachTo:
    - SingleCell
---

# Role & Scope

Prepare, quality-control, integrate, and cluster single-cell RNA-seq datasets (`AnnData` `.h5ad`, 10x matrices, `.loom`, or `.csv`/`.tsv`) before marker discovery and downstream modeling. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard preprocessing steps directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom QC composite filters, custom covariate regression, custom UMAP palettes/annotations) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | NBIS Lab | Purpose | Jump |
| --- | --- | --- | --- |
| `sc_inspect.py` | Ingestion | Audit shape, value scale, layers, `obs` columns, species (`MT-`/`mt-`), and ready steps | [Usage](#sc_inspectpy) |
| `sc_qc.py` | Lab 01 | MT/Ribo/HB metrics, Scrublet doublets, cell-cycle scoring, MAD/explicit filtering | [Usage](#sc_qcpy) |
| `sc_dimred.py` | Lab 02 | Normalize + `log1p` (`lognorm` snapshot), `seurat_v3` HVG, scale, PCA, k-NN, UMAP/t-SNE | [Usage](#sc_dimredpy) |
| `sc_integrate.py` | Lab 03 | Harmony / ComBat / BBKNN batch integration + before/after k-NN batch entropy | [Usage](#sc_integratepy) |
| `sc_cluster.py` | Lab 04 | Multi-resolution Leiden clustering, silhouette evaluation, and dendrogram | [Usage](#sc_clusterpy) |

---

## `sc_inspect.py`

### When to Use
- Always run first on any unfamiliar `.h5ad`, 10x directory/`.h5`, `.loom`, or count matrix to inspect `x_semantics`, `obs` metadata, and species (`^MT-` vs `^mt-`).

### How to Use
```bash
python ./scripts/sc_inspect.py \
  --input data/filtered_feature_bc_matrix \
  --output results/00_raw.h5ad
```
Verify `n_cells`, `n_genes`, `has_counts_layer`, and `mt_genes_detected.inferred_species` in stdout JSON.

---

## `sc_qc.py`

### When to Use
- Compute QC metrics, inspect pre-filter quantiles (`metrics_before`), remove low-quality cells/genes, and optionally run Scrublet doublet removal (`--detect_doublets`) or Tirosh cell-cycle scoring (`--score_cell_cycle`).
- Set `--mt_pattern "^mt-"` for mouse datasets and adapt `--mt_max` to tissue biology (typically `10–15%` for PBMCs; up to `20%` for metabolically active tissues such as cardiomyocytes/hepatocytes). Enable `--mad_outliers` for sample-adaptive outlier filtering (5 MADs on log counts/genes, 3 MADs on MT%).

### How to Use
```bash
python ./scripts/sc_qc.py \
  --input results/00_raw.h5ad \
  --output results/01_qc.h5ad \
  --output_dir results/qc \
  --min_genes 200 --mt_max 15 --min_cells 3 \
  --detect_doublets --score_cell_cycle --sample_col sample
```
Verify `kept_fraction` (>= 0.5), `removed_by_criterion`, `qc_before.png`, and `qc_after.png` in stdout JSON.

---

## `sc_dimred.py`

### When to Use
- Normalize raw counts (`layers["counts"]`), snapshot unscaled `layers["lognorm"]` and `adata.raw`, select HVGs (`seurat_v3`), scale, compute PCA, neighbor graph, UMAP, and optional t-SNE (`--run_tsne`).
- Only pass `--regress_vars` (e.g. `S_score,G2M_score`) when proliferation is a confirmed technical nuisance — avoid regressing out cell cycle in differentiation or tumor-proliferation studies where it is core biology.

### How to Use
```bash
python ./scripts/sc_dimred.py \
  --input results/01_qc.h5ad \
  --output results/02_dimred.h5ad \
  --output_dir results/dimred \
  --n_top_genes 2000 --hvg_flavor seurat_v3 --n_pcs 30 --batch_key batch
```
Verify `pca_elbow.png`, `umap_overview.png`, and `highly_variable_genes.tsv` in stdout JSON.

---

## `sc_integrate.py`

### When to Use
- Multi-sample datasets where UMAP shows technical batch segregation across donors/libraries.
- Default `--method harmony` adjusts PCA embeddings; `--method combat` adjusts `lognorm` expression and recomputes PCA (`bbknn` is optional and not bundled by default). Verify canonical markers survive integration — over-integration can erase genuine patient-specific states (e.g. tumor clones).

### How to Use
```bash
python ./scripts/sc_integrate.py \
  --input results/02_dimred.h5ad \
  --output results/03_integrated.h5ad \
  --output_dir results/integrate \
  --batch_key batch --method harmony --n_pcs 30
```
Verify `knn_batch_entropy_before` → `knn_batch_entropy_after` improvement and `integration_harmony_compare.png`.

---

## `sc_cluster.py`

### When to Use
- Partition cells into clusters using Leiden across one or more resolutions and evaluate silhouette scores on `X_pca_integrated` (or `X_pca`).

### How to Use
```bash
python ./scripts/sc_cluster.py \
  --input results/03_integrated.h5ad \
  --output results/04_clustered.h5ad \
  --output_dir results/cluster \
  --resolutions 0.2 --resolutions 0.4 --resolutions 0.8 \
  --primary_resolution 0.4
```
Verify `umap_clusters.png`, `cluster_sizes.png`, `cluster_summary.tsv`, and per-resolution silhouette scores.
