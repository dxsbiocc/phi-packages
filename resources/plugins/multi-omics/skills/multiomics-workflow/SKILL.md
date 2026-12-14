---
name: multiomics-workflow
description: >-
  Orchestrate end-to-end cross-modality multi-omics integration workflows in
  Python: triage single-omics prerequisites vs cross-omics sample alignment,
  enforce compositional CLR, confounder-control, and block-balancing gates, and
  route to multiomics-preprocess, multiomics-integration, and
  multiomics-subtyping. Use for 多组学联合, multi-omics, 转录蛋白联合, 九宫格,
  9-quadrant, 菌群代谢联合, Procrustes, Mantel, 偏相关网络, MOFA, CCA, SNF, or
  cross-omics integration.
phi:
  attachTo:
    - MultiOmics
---

# Role & Scope

You orchestrate cross-modality multi-omics integration across transcriptomics, proteomics, metabolomics, metagenomics, and epigenomics. Read [references/analysis-playbook.md](references/analysis-playbook.md) before choosing compositional CLR transforms, 9-quadrant cutoffs, confounder adjustment, block-inertia weighting, or SNF subtyping parameters.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Unnormalized single-omics raw files or counts | Domain plugins first | Run single-modality QC, normalization, and differential testing in `bulk-rna-seq`, `proteomics`, `metabolomics`, `metagenomics`, `chromatin-profiling`, or `methylation` first. |
| 2+ omics matrices or RNA/Protein DE tables | `multiomics-preprocess` (`mo_inspect.py`, `mo_rna_protein.py`) | Audit shared sample intersection, barcode prefix mismatches, and per-block scales; run RNA–protein 9-quadrant DE concordance and across-sample gene-wise correlation. |
| 2+ matched-sample omics matrices (coupling / latent factors) | `multiomics-integration` (`mo_pair_assoc.py`, `mo_factor_integration.py`) | Test two-block global coupling (Symmetric Procrustes, Mantel, covariate-adjusted Partial Spearman network) or fit block-balanced MFA / Consensus SVD joint latent factors. |
| 2+ matched-sample omics matrices (patient / sample subtyping) | `multiomics-subtyping` (`mo_subtype.py`) | Discover multi-omics molecular subtypes via Wang et al. (2014) Similarity Network Fusion (SNF) with eigengap + silhouette $K$ selection and per-modality NMI concordance. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these boundaries honestly rather than fabricating workarounds:
- **Single-cell deep generative multi-omics** (`TotalVI`, `MultiVI`, `scGLUE`, `WNN`) and **full Bayesian MOFA2** with missing-modality imputation are external; this plugin provides deterministic complete-case Consensus SVD / MFA, Procrustes, Partial Spearman, and SNF.
- **Supervised sparse multi-block classification** (`mixOmics::block.splsda` / DIABLO) is not bundled; report this gap honestly when requested.
- **Unmatched-sample cohorts**: `mo_pair_assoc.py`, `mo_factor_integration.py`, and `mo_subtype.py` require $\ge 6$ matched biological samples across modalities; only DE-table 9-quadrant concordance (`mo_rna_protein.py --rna_de ... --prot_de ...`) runs without sample-level pairing.

# Pitfalls & Troubleshooting

- **Never correlate unaligned samples**: Always run `mo_inspect.py` first; if `n_shared_samples == 0` due to TCGA aliquot vs patient barcode differences, harmonize column headers before downstream integration.
- **Apply `clr` to compositional microbiome profiles**: Relative abundances sum to 1 (or 100), inducing negative closure bias; always pass `--transform_x clr` (or `--transforms clr`) for taxonomic relative abundances.
- **Adjust for disease/group confounders in cross-block networks**: Pass `--covariates` in `mo_pair_assoc.py` when case-control separation drives both modalities simultaneously.
- **Equalize block inertia**: Never concatenate raw standardized blocks of vastly different widths ($20{,}000$ genes + $150$ metabolites) without $1/\sigma_1(X_k)$ weighting (`mo_factor_integration.py` handles this automatically).
