---
name: scrnaseq-downstream
description: >-
  Downstream single-cell systems biology in Python/Scanpy (NBIS Lab 07 +
  replicate & regulatory modeling): PAGA/Diffusion Map/DPT trajectory inference,
  replicate-level pseudobulk aggregation for DESeq2/edgeR, propeller-style
  differential cell-type abundance, CellPhoneDB-style heteromeric L-R
  communication, and weighted ULM / AUCell TF regulon activity.
phi:
  environment: plugin:single-cell
  tools: ./tools.yaml
  attachTo:
    - SingleCell
---

# Role & Scope

Run lineage trajectory reconstruction, replicate-level differential expression/abundance modeling, intercellular ligand-receptor screening, and transcription factor regulon analysis on annotated `.h5ad` objects. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run unmodified standard analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (branch-specific pseudotime gene models, custom L-R databases, custom TF regulon plots) or standalone reproducible project scripts, copy the script + `../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Stage | Purpose | Jump |
| --- | --- | --- | --- |
| `sc_trajectory.py` | Lab 07 | PAGA coarse graph, Diffusion Map, Diffusion Pseudotime (DPT), and pseudotime genes | [Usage](#sc_trajectorypy) |
| `sc_pseudobulk.py` | Replicate DE | Aggregate raw counts into `pseudobulk_counts.tsv` + samplesheet for DESeq2/edgeR | [Usage](#sc_pseudobulkpy) |
| `sc_composition.py` | Composition DA | Replicate-level `logit`/`arcsin` proportion transform + Welch t-test/ANOVA + BH FDR | [Usage](#sc_compositionpy) |
| `sc_communication.py` | Signaling | CellPhoneDB-style heteromeric ligand-receptor permutation screening | [Usage](#sc_communicationpy) |
| `sc_regulon.py` | Regulatory | Weighted ULM or rank-based AUCell TF regulon activity | [Usage](#sc_regulonpy) |
| `sc_perturbation.py` | Perturb-seq | Replicate-aware Mixscape KO/NP classification + E-distance permutation test | [Usage](#sc_perturbationpy) |
| `sc_cnv.py` | Tumor CNV | Sliding-window chromosomal CNV inference & malignant cell classification | [Usage](#sc_cnvpy) |

---

## `sc_trajectory.py`

### When to Use
- Model continuous differentiation or activation trajectories after clustering/annotation.
- Always specify `--root_cluster` or `--root_gene` from biological knowledge (e.g. stem/progenitor marker) rather than relying on an arbitrary default.

### How to Use
```bash
python ./scripts/sc_trajectory.py \
  --input results/06_annotated.h5ad \
  --output results/07_trajectory.h5ad \
  --output_dir results/trajectory \
  --group_by cell_type --root_cluster Progenitor --n_dcs 10
```
Verify `unreachable_cells`, `trajectory_paga.png`, `trajectory_pseudotime_umap.png`, and `pseudotime_genes.tsv`.

---

## `sc_pseudobulk.py`

### When to Use
- Multi-sample case-vs-control comparisons where biological replicate is the statistical unit (avoids single-cell pseudoreplication).
- Outputs `pseudobulk_counts.tsv` (`gene_id` first column) and `pseudobulk_samplesheet.tsv` compatible with `bulk-rna-seq` / DESeq2 / edgeR.

### How to Use
```bash
python ./scripts/sc_pseudobulk.py \
  --input results/06_annotated.h5ad \
  --output_dir results/pseudobulk_cd4 \
  --sample_col sample --condition_col condition \
  --group_by cell_type --subset_value CD4_T --min_cells 10
```
Verify `n_profiles`, `dropped_profiles`, and replicate counts per condition in stdout JSON.

---

## `sc_composition.py`

### When to Use
- Test whether cell-type proportions shift between experimental conditions across biological replicates (`--sample_col`, `--condition_col`) via `logit` or `arcsin`-sqrt transformation + Welch's t-test (2 groups) or one-way ANOVA (≥3 groups) + BH FDR. Requires ≥2 biological replicates per condition.

### How to Use
```bash
python ./scripts/sc_composition.py \
  --input results/06_annotated.h5ad \
  --output_dir results/composition \
  --group_by cell_type --sample_col sample --condition_col condition \
  --transform logit
```
Verify `composition_proportions.tsv`, `composition_da_results.tsv`, and `composition_stacked_bar.png`.

---

## `sc_communication.py`

### When to Use
- Screen potential directed ligand-receptor signaling between cell populations using the built-in curated L-R starter panel or an OmniPath `ligrecextra` table (`sc_fetch_genesets.py`).
- Expression co-occurrence reflects signaling *potential*, not physical contact.

### How to Use
```bash
python ./scripts/sc_communication.py \
  --input results/06_annotated.h5ad \
  --output_dir results/communication \
  --group_by cell_type --min_pct 0.1 --n_perms 200 --max_fdr 0.05
```
Verify `lr_interactions.tsv` and `lr_hub_heatmap.png`.

---

## `sc_regulon.py`

### When to Use
- Infer per-cell transcription factor activity from a CollecTRI/DoRothEA TF-target network (accepts OmniPath `source_genesymbol`/`target_genesymbol` + `is_stimulation`/`is_inhibition` directly from `sc_fetch_genesets.py`, or custom `source`/`target`/`weight` tables) using weighted `--method ulm` or `--method aucell`.

### How to Use
```bash
python ./scripts/sc_regulon.py \
  --input results/06_annotated.h5ad \
  --network references/genesets/human_collectri.tsv \
  --output results/08_regulon.h5ad \
  --output_dir results/regulon \
  --group_by cell_type --method ulm --min_targets 5
```
Verify `regulon_activity_by_group.tsv` and `regulon_heatmap.png`.

---

## `sc_perturbation.py`

### When to Use
- Analyze pooled CRISPR/Perturb-seq screens: subtract replicate-matched control neighborhoods (Mixscape), separate truly perturbed (`KO`) from escaping (`NP`) cells via control-anchored GMM, and rank perturbation strength via E-distance permutation FDR.

### How to Use
```bash
python ./scripts/sc_perturbation.py \
  --input results/05_clustered.h5ad \
  --output results/08_perturbation.h5ad \
  --output_dir results/perturbation \
  --pert_col perturbation --control NT --split_by replicate
```
Verify `perturbation_summary.tsv`, `mixscape_cell_classification.tsv`, and `perturbation_overview.png`.

---

## `sc_cnv.py`

### When to Use
- Distinguish malignant aneuploid cells from normal diploid cells in tumor scRNA-seq using sliding-window chromosomal expression smoothing anchored on normal `--ref_groups` (e.g. T cells, macrophages, endothelial cells).

### How to Use
```bash
python ./scripts/sc_cnv.py \
  --input results/06_annotated.h5ad \
  --gene_order references/gene_order.tsv \
  --output results/08_cnv.h5ad \
  --output_dir results/cnv \
  --group_by cell_type --ref_groups T_cell,Macrophage
```
Verify `cnv_cell_scores.tsv`, `cnv_group_summary.tsv`, `cnv_chr_summary.tsv`, and `sc_cnv_heatmap.png`.
