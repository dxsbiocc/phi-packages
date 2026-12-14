---
name: multiomics-integration
description: >-
  Test global two-block cross-omics coupling (Symmetric Procrustes and Mantel
  permutation tests) and build covariate-adjusted Partial Spearman feature-pair
  networks (e.g. microbiome-metabolome with CLR); and fit block-balanced
  multi-omics joint latent factor models (MFA / Consensus SVD with 1/sigma_1
  block scaling) reporting per-modality variance explained and top signed
  feature loadings. Use after multiomics-preprocess inspection.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Quantify global and feature-level coupling between two omics blocks (`mo_pair_assoc.py`) and decompose 2+ matched-sample omics modalities into block-balanced shared and modality-specific latent factors (`mo_factor_integration.py`). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run `mo_pair_assoc.py` and `mo_factor_integration.py` directly from the plugin for standard cross-block coupling and MFA/Consensus SVD integration. Whenever you need custom distance metrics, custom feature pre-filtering, or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mo_pair_assoc.py` | Two-block Symmetric Procrustes, Mantel test & covariate-adjusted Partial Spearman network | [Usage](#mo_pair_assocpy) |
| `mo_factor_integration.py` | Block-balanced MFA / Consensus SVD joint latent factors, per-block $R^2$ & top loadings | [Usage](#mo_factor_integrationpy) |

---

## `mo_pair_assoc.py`

### When to Use
- Run on two matched-sample omics matrices ($\ge 6$ shared samples; $\ge 15$ recommended for stable partial correlations), such as microbiome $\times$ metabolome or transcriptome $\times$ metabolome.
- Pass `--transform_x clr` (or `--transform_y clr`) for compositional relative-abundance matrices.
- Pass `--metadata` and `--covariates` (e.g. `group age bmi batch`) to compute **Partial Spearman** correlations and prevent case-control confounding from creating spurious cross-block edges.

### How to Use
```bash
python ./scripts/mo_pair_assoc.py \
  --matrix_x data/microbiome_rel.tsv \
  --matrix_y data/metabolome_log2.tsv \
  --name_x Microbiome --name_y Metabolome \
  --transform_x clr --transform_y none \
  --metadata data/samples.tsv --group_col group --covariates age \
  --permutations 999 \
  --output_dir results/pair_assoc
```
Verify `procrustes.m2`, `procrustes.pvalue`, `mantel.r`, `mantel.pvalue`, `network.method`, and `network.n_sig_edges` in stdout JSON.

---

## `mo_factor_integration.py`

### When to Use
- Run across $K \ge 2$ matched-sample omics modalities to extract shared latent biological axes (Escofier-Pagès MFA / Consensus SVD with $1/\sigma_1(X_k)$ block-inertia normalization) and separate **shared multi-omics factors** from **modality-dominant factors**.

### How to Use
```bash
python ./scripts/mo_factor_integration.py \
  --matrices rna=data/rna_norm.tsv protein=data/prot_log2.tsv microbiome=data/taxa_rel.tsv \
  --metadata data/samples.tsv --group_col group \
  --n_factors 5 \
  --output_dir results/factors
```
Inspect `factor_variance_explained`, `group_associations`, `shared_factor_scores.tsv`, `block_variance_explained.tsv`, `top_feature_loadings.tsv`, and `multiomics-factors.png`.

---

# Pitfalls & Troubleshooting

- **Non-significant global coupling**: When both `procrustes.pvalue > 0.05` and `mantel.pvalue > 0.05`, report explicitly that global multivariate geometry does not couple significantly and treat isolated FDR-passing feature pairs as localized hypotheses.
- **Group-driven correlation hairballs**: If `--group_col` is supplied for plotting without `--covariates`, cross-block edges may simply reflect case-vs-control separation; pass `--covariates <group_col>` to test within-group coupling.
- **Block dimension imbalance**: `mo_factor_integration.py` divides each standardized block by $\sigma_1(X_k)$ so a 20k-gene RNA matrix does not overwhelm a 150-metabolite panel.
