---
name: multiomics-subtyping
description: >-
  Discover multi-omics molecular subtypes across 2+ matched modalities using
  Wang et al. (2014) Similarity Network Fusion (SNFtool): scaled exponential
  sample affinity kernels, iterative K-NN network fusion, eigengap + silhouette
  K selection, per-modality NMI concordance, external clinical ARI/NMI
  validation, and optional Kaplan-Meier survival stratification.
phi:
  environment: plugin:multi-omics
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Perform downstream unsupervised multi-omics molecular subtyping via **Similarity Network Fusion (`SNFtool`)** (Wang et al., *Nature Methods* 2014), with automatic $K$ selection, per-modality NMI concordance, clinical label validation, and optional Kaplan–Meier survival stratification (`survival`/`survminer`). Full CLI flags live in [tools.yaml](tools.yaml).

> **Heavy Analysis Boundary**: `mo_subtype.R` handles complete-case cohorts up to a few thousand samples efficiently in R. If your cohort has **substantial missing views** (many patients missing 1+ modalities), train a joint latent space first using the heavy **`local/modules/mofa2-train`** wrapper (`multiomics-integration`), then cluster on the resulting MOFA factors.

**Workspace rule**: Run `mo_subtype.R` directly from the plugin for standard SNF subtyping. Whenever you need custom distance metrics, competing-risk endpoints, or standalone reproducible project scripts, copy `scripts/mo_subtype.R` + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mo_subtype.R` | `SNFtool` multi-omics fusion, eigengap/silhouette $K$ selection, NMI concordance & KM survival validation | [Usage](#mo_subtyper) |

---

## `mo_subtype.R`

### When to Use
- Run across $K \ge 2$ matched-sample omics matrices ($\ge 6$ shared samples) to identify consensus molecular subtypes.
- Omit `--k_clusters` to select optimal $K \in [2, 6]$ automatically via `SNFtool::estimateNumberOfClustersGivenGraph` + silhouette score.
- Pass `--metadata` with `--group_col` for ARI/NMI/$\chi^2$ concordance, and `--time_col` + `--event_col` for Kaplan–Meier log-rank survival validation.

### How to Use
```bash
Rscript ./scripts/mo_subtype.R \
  --matrices rna=data/rna_norm.tsv,protein=data/prot_log2.tsv,microbiome=data/taxa_rel.tsv \
  --transforms rna=zscore,protein=zscore,microbiome=clr \
  --metadata data/clinical.tsv --group_col stage --time_col os_months --event_col os_event \
  --n_neighbors 15 --n_iters 20 \
  --output_dir results/snf
```
Verify `k_clusters`, `silhouette_score`, `modalities[*].modality_concordance_nmi`, `group_association`, and `survival_validation` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Low silhouette score (`< 0.25`)**: Weak cluster separation suggests a continuous molecular gradient rather than discrete subtypes; verify with `mo_factor_integration.R` or `local/modules/mofa2-train` before asserting discrete classes.
- **Single-modality dominance**: Always inspect `modalities[*].modality_concordance_nmi` — if one modality has near-zero NMI with the fused subtypes while others align strongly, disclose which modalities actually drive the partition.
- **Small cohort `n_neighbors` stability**: For $N < 25$, silhouette scores have high variance and cluster boundaries are sensitive to `--n_neighbors`; test stability across nearby values (e.g. `6, 10, 15`) before asserting discrete subtypes.
