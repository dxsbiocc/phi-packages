---
name: proteomics-de-ptm
description: >-
  Differential protein abundance modeling (Smyth empirical-Bayes moderated t-test
  and moderated linear models with covariates and paired-sample blocking, Welch
  t-test, or Mann-Whitney U with BH FDR, volcano and MA plots) and PTM/
  phosphoproteomics site-level differential analysis with total-protein
  abundance normalization (site_log2 - protein_log2) and Kinase-Substrate
  Enrichment Analysis (KSEA).
phi:
  environment: plugin:proteomics
  tools: ./tools.yaml
  attachTo:
    - Proteomics
---

# Role & Scope

Run statistically defensible differential abundance testing on log2-scale normalized protein matrices and site-level PTM/phosphoproteomics matrices, including covariate-adjusted or paired-sample empirical-Bayes linear models and KSEA kinase activity scoring. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard contrasts directly from the plugin. Whenever you need custom interaction terms, multi-group contrasts, or custom plotting aesthetics, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `prot_de.R` | Empirical-Bayes moderated t-test / linear model (+ covariates / paired), Welch, or Mann-Whitney U + volcano/MA | [Usage](#prot_der) |
| `prot_ptm.R` | Protein-normalized PTM/phosphosite differential testing (+ covariates / paired) & KSEA kinase activity | [Usage](#prot_ptmr) |

---

## `prot_de.R`

### When to Use
- Input is a **log2-scale**, contaminant-free, normalized protein intensity matrix (e.g., `processed_matrix.tsv` from `prot_qc_impute.R` or `protein_matrix.tsv` from `prot_rollup.R`) plus sample metadata.
- Default `--method moderated_t` applies Smyth (2004) empirical-Bayes variance shrinkage across all quantified proteins, stabilizing small-n comparisons (`n = 3–6` per group).
- Pass `--covariates batch,age` and/or `--paired_col donor` for moderated linear model adjustment (requires `--method moderated_t` when `--covariates` is set).

### How to Use
```bash
Rscript ./scripts/prot_de.R \
  --input results/qc/processed_matrix.tsv \
  --metadata data/metadata.tsv \
  --group_col condition --case treated --control control \
  --method moderated_t --fdr 0.05 --log2fc 1.0 \
  --output_dir results/de
```
Verify `n_tested`, `n_up`, `n_down`, `empirical_bayes` (`d0`, `s0`, `shrunk`), `de_table`, `de-volcano.png`, and `de-ma.png` in stdout JSON.

---

## `prot_ptm.R`

### When to Use
- Input is a **log2-scale** PTM/phosphosite matrix (`site_id`, optional parent `protein_id`/`gene` column, and sample columns) plus metadata.
- Whenever a matched total-protein log2 matrix exists, **always** pass `--protein_matrix` so `prot_ptm.R` computes `site_log2 - protein_log2` before differential testing, separating genuine stoichiometry changes from total protein abundance shifts.
- Supply `--kinase_table` (user-provided or fetched via `prot_fetch_db.R --resource kinase_substrates`) to compute KSEA z-scores, two-sided p-values, BH FDR, and `ksea-barplot.png`.

### How to Use
```bash
Rscript ./scripts/prot_ptm.R \
  --ptm_matrix data/phospho_sites.tsv \
  --protein_matrix results/qc/processed_matrix.tsv \
  --metadata data/metadata.tsv \
  --group_col condition --case treated --control control \
  --kinase_table results/db/omnipath_kinase_substrates_human.tsv \
  --min_substrates 3 --fdr 0.05 --log2fc 1.0 \
  --output_dir results/ptm
```
Verify `protein_normalized`, `n_sites_protein_normalized`, `n_up`, `n_down`, `ksea.n_kinases_tested`, `ksea.n_significant`, `ptm_de_table`, `ptm-volcano.png`, and `ksea-barplot.png`.

---

## `tpp_stability` (`prot_tpp_stability.R`)

### When to Use
- **Temperature-resolved TPP / CETSA (`--mode tpp`)**: Fit nested 4-parameter sigmoid melting curves and run empirical-Bayes **NPARC** F-tests (Childs et al., *MCP* 2019; Savitski et al., *Science* 2014) to detect ligand-induced $\Delta T_m$ shifts.
- **Pooled-temperature PISA (`--mode pisa`)**: Test integral solubility shifts ($\Delta S_m$; Gaetani et al., *JPR* 2019) via `limma` moderated t-test.

### How to Use
```bash
Rscript ./scripts/prot_tpp_stability.R \
  --input data/tpp_ratios.tsv --metadata data/tpp_meta.tsv \
  --mode tpp --group_col condition --temp_col temperature \
  --case Drug --control Vehicle --fdr 0.05 --min_delta_tm 1.0 \
  --output_dir results/tpp
```
Verify `n_proteins_tested`, `n_stabilized`, `n_destabilized`, `tpp_stability_results.tsv`, and `tpp_stability_overview.png`.

---

# Pitfalls & Troubleshooting

- **Rank-deficient design matrix**: Passing a subject-level covariate (e.g., `sex` or `age`) together with `--paired_col donor` creates exact collinearity with donor fixed effects; `prot_de.R` and `prot_ptm.R` will fail loudly. Remove time-invariant subject covariates when using `--paired_col`.
- **Small replicate warning**: When any group has `n < 3`, interpret BH FDR cautiously and report the small-n warning verbatim.
- **Site ID separator mismatch in KSEA**: Ensure the site naming convention in `--ptm_matrix` (e.g., `AKT1_S473` vs `AKT1:S473`) matches `--kinase_table` (`--site_sep _` vs `--site_sep :` in `prot_fetch_db.R`), otherwise KSEA will report zero matched substrates.
