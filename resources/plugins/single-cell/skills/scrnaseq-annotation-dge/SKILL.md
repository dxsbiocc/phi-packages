---
name: scrnaseq-annotation-dge
description: >-
  Cluster marker discovery, condition differential expression, cell-type
  annotation, gene-set scoring/ORA, and MSigDB/OmniPath resource fetching for
  single-cell RNA-seq in Python/Scanpy (NBIS Labs 05-06): Wilcoxon/t-test/logreg
  DGE on unscaled lognorm, canonical panel scoring, sc.tl.ingest label transfer,
  explicit cluster mapping, and module scoring + hypergeometric ORA.
phi:
  environment: plugin:single-cell
  tools: ./tools.yaml
  attachTo:
    - SingleCell
  networkHosts:
    - host: data.broadinstitute.org
      purpose: Download MSigDB gene-set GMT files on demand (sc_fetch_genesets.py).
      dataSent: none
    - host: omnipathdb.org
      purpose: Download CollecTRI regulons and ligrecextra L-R tables on demand (sc_fetch_genesets.py).
      dataSent: none
---

# Role & Scope

Identify cluster markers and condition DEGs on unscaled `lognorm` expression, assign biologically validated cell types, and interpret functional gene-set enrichment. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/utility steps (e.g. `sc_fetch_genesets.py`) directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (tissue-specific marker panels, custom volcano gene highlights, custom ORA backgrounds) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | NBIS Lab | Purpose | Jump |
| --- | --- | --- | --- |
| `sc_dge.py` | Lab 05 | Cluster markers (`rank_genes_groups`) & pairwise condition DGE on unscaled `lognorm` | [Usage](#sc_dgepy) |
| `sc_celltype.py` | Lab 06 | Marker-panel scoring, `sc.tl.ingest` reference label transfer, or explicit mapping | [Usage](#sc_celltypepy) |
| `sc_geneset.py` | Lab 05/06 | `sc.tl.score_genes` module scoring + hypergeometric marker ORA | [Usage](#sc_genesetpy) |
| `sc_fetch_genesets.py` | Resources | Download & SHA-256 cache MSigDB GMTs and OmniPath CollecTRI / L-R tables | [Usage](#sc_fetch_genesetspy) |

---

## `sc_dge.py`

### When to Use
- Discover one-vs-rest cluster marker genes (`--group_by leiden`) or exploratory pairwise condition DEGs (`--group1 stim --group2 ctrl`, optionally restricted to `--subset_col cell_type --subset_value CD4_T`).
- Always confirm multi-sample condition DE via `sc_pseudobulk.py` (`scrnaseq-downstream`) + DESeq2/edgeR to avoid pseudoreplication.

### How to Use
```bash
# Cluster markers
python ./scripts/sc_dge.py \
  --input results/04_clustered.h5ad \
  --output results/05_markers.h5ad \
  --output_dir results/dge_markers \
  --group_by leiden --method wilcoxon --min_logfc 0.25 --max_padj 0.05

# Pairwise condition comparison inside one cell type
python ./scripts/sc_dge.py \
  --input results/06_annotated.h5ad \
  --output_dir results/dge_cd4 \
  --group_by condition --group1 stim --group2 ctrl \
  --subset_col cell_type --subset_value CD4_T
```
Verify `dge_all.tsv`, `dge_significant.tsv`, and `markers_dotplot.png` / `dge_volcano.png`.

---

## `sc_celltype.py`

### When to Use
- Annotate clusters with built-in/custom marker panels (`--method panel`), project onto a labeled reference `.h5ad` (`--method ingest`), or apply curated cluster labels (`--method mapping`).

### How to Use
```bash
# Marker-panel scoring
python ./scripts/sc_celltype.py \
  --input results/05_markers.h5ad \
  --output results/06_annotated.h5ad \
  --output_dir results/celltype \
  --method panel --min_score 0.1

# Curated mapping after reviewing markers
python ./scripts/sc_celltype.py \
  --input results/05_markers.h5ad \
  --output results/06_annotated.h5ad \
  --output_dir results/celltype_final \
  --method mapping --mapping "0=CD4_T,1=CD14_Monocyte,2=B_cell"
```
Verify `cluster_annotations.tsv` and `umap_annotated.png` (plus `annotation_score_heatmap.png` and `annotation_marker_dotplot.png` in `panel` mode).

---

## `sc_geneset.py`

### When to Use
- Score pathway or signature GMT/JSON gene sets per cell on unscaled `lognorm` expression and optionally run hypergeometric ORA on `dge_significant.tsv`.

### How to Use
```bash
python ./scripts/sc_geneset.py \
  --input results/06_annotated.h5ad \
  --genesets references/genesets/human_hallmark.gmt \
  --markers_table results/dge_markers/dge_significant.tsv \
  --group_by cell_type \
  --output_dir results/geneset
```
Verify `geneset_scores_by_group.tsv`, `geneset_ora.tsv`, and `geneset_score_heatmap.png`.

---

## `sc_fetch_genesets.py`

### When to Use
- Fetch and SHA-256 cache MSigDB GMTs (`hallmark`, `reactome`, `go_bp`, `celltype`) or OmniPath networks (`collectri`, `ligrecextra`) for `human` or `mouse`.

### How to Use
```bash
python ./scripts/sc_fetch_genesets.py \
  --resource hallmark --species human --output_dir references/genesets
```
Verify `output_file` and `sha256` in stdout JSON.
