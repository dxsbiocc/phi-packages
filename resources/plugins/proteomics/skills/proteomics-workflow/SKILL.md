---
name: proteomics-workflow
description: >-
  Orchestrate end-to-end downstream quantitative MS proteomics and PTM/
  phosphoproteomics workflows in Python (phi:base@1): triage raw MS files
  (.raw/.d/.mzML) vs MaxQuant/DIA-NN/FragPipe/Spectronaut peptide, protein, and
  PTM tables, enforce contaminant/scale/imputation/background gates, and route
  to proteomics-preprocess, proteomics-de-ptm, and proteomics-enrichment-network.
phi:
  attachTo:
    - Proteomics
---

# Role & Scope

You orchestrate downstream quantitative MS-based proteomics and PTM/phosphoproteomics analyses running in `phi:base@1`. Your job is to triage the user's starting inputs, enforce non-negotiable proteomics QC gates, and route each stage to the appropriate executable skill. Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed normalization, imputation, and PTM stoichiometry guidance.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Raw MS spectra (`.raw`, `.d`, `.wiff`, `.mzML`) | Upstream wrapper / search engine | Run `nf-core/quantms`, DIA-NN, MaxQuant, FragPipe, or Spectronaut upstream first (spectrum searching and peptide FDR scoring are out of scope here). |
| Peptide / precursor table (DIA-NN `pr_matrix`, MaxQuant `peptides.txt`, FragPipe `combined_peptide`, generic) | `proteomics-preprocess` (`prot_rollup.py` → `prot_qc_impute.py`) | Roll up peptides to log2 protein abundances (`rrollup`/`top3`/`median`/`sum` with `unique_only` or `razor` assignment), then normalize, impute, and QC. |
| Protein-group table (MaxQuant `proteinGroups.txt`, DIA-NN `pg_matrix`, FragPipe `combined_protein`, Spectronaut, generic) | `proteomics-preprocess` (`prot_inspect.py` → `prot_qc_impute.py`) | Audit export format, contaminants/decoys, raw vs log2 scale, missingness, and batch-condition collinearity → filter contaminants, log2-transform, normalize (`median`/`quantile`), impute (`minprob`/`knn`/`none`), optional ComBat batch correction, and PCA/QC. |
| Normalized log2 protein matrix + metadata | `proteomics-de-ptm` (`prot_de.py`) | Run Smyth empirical-Bayes moderated t-test / linear model (supporting `--covariates` and `--paired_col`), Welch t-test, or Mann-Whitney U with BH FDR, volcano, and MA plots. |
| PTM / phosphosite table (+ optional matched total-protein matrix & kinase-substrate table) | `proteomics-de-ptm` (`prot_ptm.py`) | Normalize site abundances against total protein (`site_log2 - protein_log2`), test site-level differential regulation (+ covariates/paired), and run KSEA kinase activity scoring. |
| Full DE table / processed matrix / missing GMT or KSEA tables | `proteomics-enrichment-network` (`prot_fetch_db.py`, `prot_enrichment.py`, `prot_network.py`) | Optionally fetch & SHA-256-cache OmniPath KSEA tables or MSigDB GMTs (with user consent), run detected-proteome ORA + deterministic pre-ranked GSEA, and extract co-abundance modules & hubs. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these boundaries honestly rather than improvising workarounds:
- **Raw MS spectrum search & FDR**: `.raw`, `.d`, `.wiff`, `.mzML` identification, decoy scoring, PTM site localization probability (e.g., PhosphoRS/PTMProphet), and LFQ/TMT/DIA quantification belong upstream (`nf-core/quantms`, DIA-NN, MaxQuant, FragPipe, Spectronaut).
- **TMT reporter-ion interference / IRS bridge normalization**: Standard log2 TMT protein tables work cleanly through `prot_qc_impute.py` (`--imputation knn` and optional `--batch_col` ComBat), but MS3 notch-isolation / bridge-channel internal reference scaling (IRS) is not built in.
- **No bundled commercial databases**: MSigDB GMT files and OmniPath enzyme-substrate tables are not bundled offline; use user-supplied files or fetch on demand via `prot_fetch_db.py` after user consent.
- **Structural / PPI databases**: `prot_network.py` builds data-driven co-abundance correlation networks, not physical STRING/BioGRID protein-protein interaction lookups.

# Pitfalls & Troubleshooting

- **Contaminants & decoys left in**: Always run `prot_inspect.py` and `prot_qc_impute.py` so `CON__`, `REV__`, `DECOY_`, `Potential contaminant == "+"`, `Reverse == "+"`, and `Only identified by site == "+"` rows are removed before DE.
- **Linear-scale DE**: Never run `prot_de.py` or `prot_ptm.py` on raw linear intensities; verify `log2` scale first.
- **Wrong imputation mechanism**: Use `minprob` (left-censored MNAR) for LFQ/DIA low-abundance dropouts, `knn` (MAR) for TMT or random dropouts, and `none` when missingness is negligible.
- **Unnormalized PTM changes**: Without `--protein_matrix`, PTM fold-changes confound total protein abundance shifts with genuine stoichiometry changes; always disclose when total-protein normalization was not applied.
- **Genome-wide ORA background**: MS proteomics detects a biased subset (~3,000–9,000 proteins); `prot_enrichment.py` strictly uses the full quantified proteome from `prot_de.py` as the ORA universe.
