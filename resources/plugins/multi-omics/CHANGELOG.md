# Changelog — multi-omics

## 2.0.0 (2026-12-15)

- Migrated all multi-omics scripts to the unified R 4.5 + Bioconductor 3.22 (`phi-r`) environment (`environments/r.yaml` and `environments/environment.yml`).
- Added supervised DIABLO integration (`mo_diablo`), MOFA2 downstream interpretation (`mo_mofa_downstream`), cross-omics pathway integration (`mo_pathway_integration`), and late-fusion benchmarking (`mo_fusion_eval`).

## 1.0.0 (2026-12-14)

- Refactored plugin into the 4-skill architecture matching the omics plugin standard:
  - `multiomics-workflow` (orchestrator-only triage & routing skill).
  - `multiomics-preprocess` (`mo_inspect.py`, `mo_rna_protein.py`, `tools.yaml`, output schemas).
  - `multiomics-integration` (`mo_pair_assoc.py`, `mo_factor_integration.py`, `tools.yaml`, output schemas).
  - `multiomics-subtyping` (`mo_subtype.py`, `tools.yaml`, output schema).
- Extracted shared utilities into `lib/_common.py` with explicit UTF-8 file I/O across all scripts.
- Updated `agents/MultiOmics.md` (`environment: phi:base@1`, all 4 skills, skill routing table) and `phi-package.yaml`.

## 0.3.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`multiomics` → `multi-omics`); skills and agents now reference `plugin:multi-omics`. The environment content and locks are unchanged; after upgrading, Phi builds the renamed environment once and garbage-collects the old one.

## 0.2.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.2.0 (2026-11-27)

- Added `mo_subtype` (`skills/multiomics-workflow/scripts/mo_subtype.py` + `schemas/subtype-result.json`): Wang et al. (2014) **Similarity Network Fusion (`SNF`)** for multi-omics molecular subtyping with automatic eigengap + silhouette $K$ selection, per-modality NMI concordance, optional metadata ARI/NMI/$\chi^2$ validation, and cluster-ordered similarity heatmap + spectral embedding figure.

## 0.1.1 (2026-11-25)

- Aligned `agents/MultiOmics.md` YAML frontmatter with the Phi Agent contract (`name`, `tools`, `skills`, `delegationMode`, `delegation`, `fallback`).

## 0.1.0 (2026-11-25)

- Initial release of the `multi-omics` plugin (`toolPrefix: mo`, agent `MultiOmics`, skill `multiomics-workflow`) in locked Python 3.13 environment `plugin:multiomics` (`darwin-arm64`, `darwin-x64`, `linux-x64`).
- Added 4 deterministic cross-omics tools with JSON output schemas, `scientificContext` annotations, and contract-1.0.0 `.phi-artifact.json` descriptors:
  - `mo_inspect`: multi-block sample intersection, barcode prefix diagnostics, scale detection, and feature overlap audit.
  - `mo_rna_protein`: 9-quadrant RNA–protein DE regulatory classification (`concordant`, `buffered`, `post_tx`, `discordant`) and matched-sample gene-wise correlation + BH FDR.
  - `mo_pair_assoc`: CLR/log1p/z-score pre-transforms, Symmetric Procrustes ($M^2$ + permutation $p$ + arrow plot), Mantel test, and covariate-adjusted Partial Spearman cross-block network.
  - `mo_factor_integration`: singular-value-balanced multi-block joint latent factor decomposition (MFA/Consensus SVD) with per-block variance explained, top loadings, and group tests.
