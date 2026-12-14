---
name: multiomics-subtyping
description: >-
  Discover multi-omics molecular subtypes across 2+ matched modalities using
  Wang et al. (2014) Similarity Network Fusion (SNF): scaled exponential sample
  affinity kernels, iterative K-NN network fusion, automatic eigengap +
  silhouette K selection, per-modality NMI concordance, optional external label
  ARI/NMI/chi-square validation, and cluster-ordered similarity heatmap +
  spectral embedding plots. Use after multiomics-preprocess inspection.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Perform unsupervised multi-omics patient/sample molecular subtyping via **Similarity Network Fusion (SNF)** (Wang et al., *Nature Methods* 2014). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run `mo_subtype.py` directly from the plugin for standard SNF subtyping. Whenever you need custom affinity metrics, survival/clinical stratification overlays, or standalone reproducible project scripts, copy `scripts/mo_subtype.py` + `../../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mo_subtype.py` | SNF multi-omics similarity fusion, eigengap/silhouette $K$ selection, NMI concordance & spectral clustering | [Usage](#mo_subtypepy) |

---

## `mo_subtype.py`

### When to Use
- Run across $K \ge 2$ matched-sample omics matrices ($\ge 6$ shared samples) to identify consensus molecular subtypes.
- Omit `--k_clusters` to select optimal $K \in [2, 6]$ automatically via normalized Laplacian eigengap + silhouette score, or pass `--k_clusters` to evaluate a specific subtype count.
- Pass `--metadata` and `--group_col` to quantify external clinical/subtype concordance (ARI, NMI, $\chi^2$ $p$-value).

### How to Use
```bash
python ./scripts/mo_subtype.py \
  --matrices rna=data/rna_norm.tsv protein=data/prot_log2.tsv microbiome=data/taxa_rel.tsv \
  --metadata data/samples.tsv --group_col group \
  --n_neighbors 15 --n_iters 15 \
  --output_dir results/snf
```
Verify `k_clusters`, `silhouette_score`, `modalities[*].modality_concordance_nmi`, `group_association`, `snf_cluster_assignments.tsv`, `snf_fused_similarity.tsv`, and `snf_fused_heatmap_embedding.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Low silhouette score (`< 0.25`)**: Weak cluster separation suggests a continuous molecular gradient rather than discrete subtypes; verify with `mo_factor_integration.py` before asserting discrete classes.
- **Single-modality dominance**: Always inspect `modalities[*].modality_concordance_nmi` — if one modality has near-zero NMI with the fused subtypes while others align strongly, disclose which modalities actually drive the partition.
- **Small cohort `n_neighbors` & hyperparameter stability**: `mo_subtype.py` automatically clamps `--n_neighbors` when $N$ is small and uses Wang et al. (2014) $\mu = 0.5$. For $N < 25$, silhouette scores have high variance and cluster boundaries are sensitive to `--n_neighbors`; test stability across nearby `--n_neighbors` values (e.g. `6, 10, 15`) before asserting discrete subtypes.
