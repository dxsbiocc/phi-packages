---
name: scatac-regulatory
description: >-
  Cis-regulatory and transcription factor inference on scATAC-seq data in
  Python/SnapATAC2: TF motif enrichment on cluster DARs (cis-BP/JASPAR),
  accessibility-matched chromVAR-style per-cell TF motif deviation Z-scores,
  and cis peak-to-gene correlation linkage within genomic distance windows.
phi:
  environment: plugin:single-cell-atac
  tools: ./tools.yaml
  attachTo:
    - SingleCellAtac
---

# Role & Scope

Infer transcription factor motif activity and enhancer-to-gene cis associations from scATAC-seq peak matrices and differentially accessible regions. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom motif PWM databases, custom cis distance windows, custom regulatory plots) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `scatac_motif.py` | TF motif enrichment on cluster DAR sets (requires reference genome FASTA) | [Usage](#scatac_motifpy) |
| `scatac_tf_deviation.py` | Accessibility-matched chromVAR-style per-cell TF motif deviation Z-scores | [Usage](#scatac_tf_deviationpy) |
| `scatac_peak2gene.py` | Cis peak-to-gene correlation linkage within `±window_bp` of TSS | [Usage](#scatac_peak2genepy) |

---

## `scatac_motif.py`

### When to Use
- Test which TF binding motifs are enriched in cluster-specific DARs (`scatac_marker_regions.tsv`).
- Requires a matching genome `FASTA` (provision via `local/modules/reference-genome-fetch` if missing). Motif enrichment indicates binding *potential*, not direct TF occupancy.

### How to Use
```bash
python ./scripts/scatac_motif.py \
  --markers results/markers/scatac_marker_regions.tsv \
  --fasta references/genome/genome.fa \
  --output_dir results/motif --max_fdr 0.05
```
Verify `n_significant` and `scatac_motif_enrichment.tsv` in stdout JSON.

---

## `scatac_tf_deviation.py`

### When to Use
- Quantify per-cell TF motif accessibility deviations (chromVAR-style Z-scores against accessibility-matched background peak sets) across cell types.

### How to Use
```bash
python ./scripts/scatac_tf_deviation.py \
  --input results/04_peak_matrix.h5ad \
  --motif_matches data/peak_motif_matches.tsv \
  --output results/06_tf_dev.h5ad \
  --output_dir results/tf_deviation \
  --group_by cell_type --n_bg 50 --min_peaks 10
```
Verify `scatac_tf_deviations.tsv` and `scatac_tf_deviation_heatmap.png`.

---

## `scatac_peak2gene.py`

### When to Use
- Link accessible cis-regulatory elements to nearby gene activity or paired multiome scRNA expression across matched barcodes (`±250 kb` default).
- Reports accessibility–expression *correlation*, not physical chromatin looping (requires Hi-C/CRISPRi for causal validation).

### How to Use
```bash
python ./scripts/scatac_peak2gene.py \
  --peak_matrix results/04_peak_matrix.h5ad \
  --gene_matrix results/05_gene_activity.h5ad \
  --gene_tss references/gene_tss.tsv \
  --output_dir results/peak2gene \
  --window_bp 250000 --min_corr 0.2 --max_fdr 0.05
```
Verify `n_significant_links` and `scatac_peak2gene_links.tsv`.

---

## `egrn` (`scatac_egrn.py`)

### When to Use
- Assemble **SCENIC+-style** enhancer-driven gene regulatory networks (`TF -> Enhancer -> Target Gene` triplets; Bravo González-Blas et al., *Nature Methods* 2023) from `scatac_peak2gene` links, `scatac_motif` peak-to-TF matches, and paired scRNA or gene-activity `.h5ad`, then score per-cell eRegulon activity and cell-type Regulon Specificity Scores (RSS; Suo et al., *Cell Reports* 2018).

### How to Use
```bash
python ./scripts/scatac_egrn.py \
  --gene_matrix results/05_gene_activity.h5ad \
  --peak2gene results/peak2gene/scatac_peak2gene_links.tsv \
  --motif_matches results/motif_matches.tsv \
  --group_by cell_type --min_p2g_r 0.2 --min_tf_r 0.15 --min_targets 5 \
  --output_dir results/egrn
```
Verify `n_triplets_validated`, `n_eregulons`, `egrn_triplets.tsv`, `eregulon_celltype_rss.tsv`, and `scatac_egrn_overview.png`.
