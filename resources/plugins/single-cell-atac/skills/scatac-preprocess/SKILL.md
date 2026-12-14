---
name: scatac-preprocess
description: >-
  Inspect, import, QC-filter, tile, embed, cluster, and batch-integrate
  single-cell ATAC-seq data in Python/SnapATAC2: fragment/peak inspection,
  n_fragment/TSSe/mito QC + Scrublet doublets, 500 bp tile matrix + ENCODE
  blacklist masking + spectral embedding + UMAP + Leiden clustering, and
  Harmony/MNN integration with k-NN batch entropy.
phi:
  environment: plugin:single-cell-atac
  tools: ./tools.yaml
  attachTo:
    - SingleCellAtac
---

# Role & Scope

Import, quality-control, embed, integrate, and cluster scATAC-seq datasets before peak calling and cis-regulatory inference. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard preprocessing steps directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom QC composite filters, custom bin sizes, custom UMAP annotations) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `scatac_inspect.py` | Inspect `fragments.tsv.gz`, BAM, `.h5ad`, or peak matrix; optionally import fragments | [Usage](#scatac_inspectpy) |
| `scatac_qc.py` | Compute TSSe, filter by `n_fragment`/TSSe/`frac_mito`, and run Scrublet doublets | [Usage](#scatac_qcpy) |
| `scatac_preprocess.py` | Build tile matrix, mask blacklist, run spectral embedding, UMAP & Leiden | [Usage](#scatac_preprocesspy) |
| `scatac_integrate.py` | Harmony or MNN batch integration on `X_spectral` + k-NN batch entropy | [Usage](#scatac_integratepy) |

---

## `scatac_inspect.py`

### When to Use
- Always run first to identify input format, verify genome build (`hg38`/`mm10`), and optionally import 10x `fragments.tsv.gz` into a backed SnapATAC2 `.h5ad`.

### How to Use
```bash
python ./scripts/scatac_inspect.py \
  --input data/fragments.tsv.gz \
  --output results/00_raw.h5ad \
  --genome hg38 --min_num_fragments 200
```
Verify `n_cells`, `has_fragments`, and `ready_steps` in stdout JSON.

---

## `scatac_qc.py`

### When to Use
- Compute TSS enrichment (`tsse`), filter low-quality barcodes (`min_counts`, `max_counts`, `min_tsse`, `max_mito`), and remove doublets (`--detect_doublets`). Pause and review if `kept_fraction < 0.5`.

### How to Use
```bash
python ./scripts/scatac_qc.py \
  --input results/00_raw.h5ad \
  --output results/01_qc.h5ad \
  --output_dir results/qc \
  --genome hg38 --min_counts 1000 --min_tsse 5.0 --max_mito 0.1 --detect_doublets
```
Verify `kept_fraction`, `removed_by_criterion`, `scatac_qc_before.png`, and `scatac_qc_after.png`.

---

## `scatac_preprocess.py`

### When to Use
- Construct 500 bp genomic tile matrices (if `n_vars == 0`), select variable features, run spectral embedding (`X_spectral`), k-NN graph, UMAP, and multi-resolution Leiden clustering.

### How to Use
```bash
python ./scripts/scatac_preprocess.py \
  --input results/01_qc.h5ad \
  --output results/02_clustered.h5ad \
  --output_dir results/preprocess \
  --bin_size 500 --n_features 50000 --n_comps 30 \
  --resolutions 0.5 --resolutions 1.0
```
Verify `scatac_umap_clusters.png` and `scatac_cluster_summary.tsv`.

---

## `scatac_integrate.py`

### When to Use
- Multi-sample scATAC cohorts with batch segregation on `X_spectral` UMAP. Verify `knn_batch_entropy_after > knn_batch_entropy_before` without erasing genuine cell-type separation.

### How to Use
```bash
python ./scripts/scatac_integrate.py \
  --input results/02_clustered.h5ad \
  --output results/03_integrated.h5ad \
  --output_dir results/integrate \
  --batch_key batch --method harmony --resolution 0.5
```
Verify `knn_batch_entropy_before` → `knn_batch_entropy_after` and `scatac_integration_harmony.png`.
