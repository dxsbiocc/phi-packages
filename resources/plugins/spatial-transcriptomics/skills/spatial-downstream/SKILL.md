---
name: spatial-downstream
description: >-
  Downstream spatial modeling in Python/Squidpy + Scanpy: spatially variable
  genes (Moran's I) and neighborhood enrichment, multicellular spatial niche
  discovery with replicate-level DA, spatial PAGA/DPT trajectories, and global
  or niche-stratified heteromeric ligand-receptor communication.
phi:
  environment: plugin:spatial-transcriptomics
  tools: ./tools.yaml
  attachTo:
    - SpatialTranscriptomics
---

# Role & Scope

Quantify spatial gene autocorrelation, cell-type colocalization, multicellular microenvironmental niches, spatial differentiation gradients, and niche-stratified cell-cell communication. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom Ripley radius grids, custom niche k-selection, custom L-R databases) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `st_spatial.py` | Spatially variable genes (Moran's I) & Squidpy neighborhood enrichment | [Usage](#st_spatialpy) |
| `st_niche.py` | Local neighborhood composition niche clustering + optional replicate DA | [Usage](#st_nichepy) |
| `st_trajectory.py` | PAGA + Diffusion Pseudotime projected onto tissue spatial coordinates | [Usage](#st_trajectorypy) |
| `st_communication.py` | Global or niche-stratified heteromeric L-R permutation screening | [Usage](#st_communicationpy) |
| `st_compare.py` | Multi-sample cohort condition comparison (domain DA, domain pseudobulk DE, spatial adjacency shift) | [Usage](#st_comparepy) |

---

## `st_spatial.py`

### When to Use
- Discover spatially variable genes (SVGs via Moran's I) and quantify spatial colocalization/avoidance between cell types or domains (Squidpy `nhood_enrichment`).

### How to Use
```bash
python ./scripts/st_spatial.py \
  --input results/04_annotated.h5ad \
  --output results/05_spatial_stats.h5ad \
  --output_dir results/spatial_stats \
  --group_by domain --n_neighs 6 --n_perms 100
```
Verify `st_moran_svg.tsv`, `st_nhood_enrichment.tsv`, and `st_nhood_enrichment.png`.

---

## `st_niche.py`

### When to Use
- Partition tissue into recurring multicellular microenvironmental niches (`obs['niche']`) by clustering local spatial neighborhood composition.
- Pass `--sample_col` and `--condition_col` (requires ≥2 biological tissue sections per condition) to run replicate-level `logit` + Welch t-test/ANOVA niche DA.

### How to Use
```bash
python ./scripts/st_niche.py \
  --input results/04_annotated.h5ad \
  --output results/06_niches.h5ad \
  --output_dir results/niches \
  --group_by domain --n_niches 5 --n_neighs 12
```
Verify `st_niche_composition.tsv`, `spatial_niches.png` (and `st_niche_da.tsv` when sample/condition are provided).

---

## `st_trajectory.py`

### When to Use
- Model spatial progression/differentiation gradients with PAGA + Diffusion Pseudotime (DPT) from a biologically chosen `--root_cluster`.

### How to Use
```bash
python ./scripts/st_trajectory.py \
  --input results/06_niches.h5ad \
  --output results/07_trajectory.h5ad \
  --output_dir results/trajectory \
  --group_by domain --root_cluster Progenitor --n_dcs 10
```
Verify `unreachable`, `spatial_pseudotime.png`, `spatial_paga.png`, and `st_pseudotime_genes.tsv`.

---

## `st_communication.py`

### When to Use
- Screen directed heteromeric L-R signaling globally or stratified per spatial niche (`--stratify_by niche`) on unscaled `lognorm` expression. Accepts curated starter L-R pairs or OmniPath `ligrecextra` TSV (`source_genesymbol`, `target_genesymbol`).

### How to Use
```bash
python ./scripts/st_communication.py \
  --input results/06_niches.h5ad \
  --output_dir results/communication \
  --group_by domain --stratify_by niche --min_pct 0.1 --n_perms 200
```
Verify `st_lr_interactions.tsv` and `st_lr_hub_heatmap.png`.

---

## `st_compare.py`

### When to Use
- Compare multi-sample spatial cohorts (`--case` vs `--control`) using biological tissue sections (`--sample_col`) as replicates (avoiding spot pseudoreplication): runs logit-transformed domain composition DA, domain-stratified pseudobulk empirical-Bayes DE, and per-slide spatial adjacency shift testing.

### How to Use
```bash
python ./scripts/st_compare.py \
  --input results/06_niches.h5ad \
  --output_dir results/condition_compare \
  --sample_col slide_id --condition_col condition \
  --group_by domain --case Tumor --control Normal
```
Verify `st_domain_composition_da.tsv`, `st_pseudobulk_de.tsv`, `st_adjacency_shift.tsv`, and `st_condition_comparison.png`.
