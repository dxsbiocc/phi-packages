# Changelog — immunoinformatics

## [1.0.0] - 2026-12-14

### Changed
- Refactored `immunoinformatics` to the modular 4-skill architecture (`immuno-workflow` orchestrator + `immuno-repertoire-qc`, `immuno-clonotype-tracking`, `immuno-hla-neoantigen`).
- Extracted shared utilities to `lib/` and moved tool parameter specifications into declarative `tools.yaml` manifests.

## 0.2.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`imm` → `immunoinformatics`); skills and agents now reference `plugin:immunoinformatics`. The environment content and locks are unchanged; after upgrading, Phi builds the renamed environment once and garbage-collects the old one.

## 0.1.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.1.0 (2026-11-26)

Initial release of the downstream immunoinformatics plugin (`toolPrefix: imm`, agent `Immunoinformatics`, private locked environment `plugin:imm`).

- `imm_repertoire_inspect`: AIRR, 10x Cell Ranger V(D)J, TRUST4, and MiXCR harmonization, productivity/frame/stop QC, Kyte-Doolittle hydropathy, and CDR3 spectratype figure.
- `imm_diversity`: Shannon entropy, Pielou clonality, Gini-Simpson, Inverse Simpson, D50, clonal homeostasis tiers, V-J pairing matrix, and optional Mann-Whitney / Kruskal-Wallis + BH FDR comparisons.
- `imm_clonotype_tracking`: Pairwise Morisita-Horn and Jaccard overlap matrices, public clonotypes, enriched 4-mer CDR3 motifs, and Fisher's exact + BH FDR longitudinal clone expansion/contraction calling.
- `imm_hla_summary`: Multi-caller 2-field (`4-digit`) HLA consensus across Class I/II loci, Class I homozygosity immune-escape flagging, and approximate pocket-Grantham HLA Evolutionary Divergence (HED).
- `imm_neoantigen_prioritize`: MHC IC50 ingestion or anchor-motif PSSM estimation, Differential Agretopicity Index (DAI), anchor vs TCR-contact classification, foreignness/hydropathy, TPM/VAF/CCF gates, and composite immunogenicity scoring (`0..100`).
