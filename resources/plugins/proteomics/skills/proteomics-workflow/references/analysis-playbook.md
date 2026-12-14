# Proteomics Downstream Analysis Playbook

## 1. Format & Scale Inspection (`prot_inspect`)
- **MaxQuant (`proteinGroups.txt`)**: look for `LFQ intensity ...` or `Intensity ...` columns and filter `Potential contaminant == "+"`, `Reverse == "+"`, `Only identified by site == "+"`.
- **DIA-NN (`report.pg_matrix.tsv`)**: protein group IDs in `Protein.Group` / `Genes`, sample columns are raw linear intensities (often > 1e4).
- **FragPipe (`combined_protein.tsv`)**: look for `... MaxLFQ Intensity` or `... Intensity` columns; `Protein` / `Gene` holds identifiers.
- **Scale check**: values with 95th percentile > 50 are almost certainly linear intensities and need `log2` transformation before normalization or differential testing.

## 2. Peptide-to-Protein Rollup (`prot_rollup`)
- **Shared-peptide policy**: `unique_only` (default) drops peptides mapping to multiple protein groups, preventing isoform cross-talk at the cost of lower coverage; `razor` (Occam's razor) assigns each shared peptide to the protein with the highest peptide support.
- **Aggregation method**: `rrollup` (default) aligns each peptide to the best-covered reference peptide on log2 scale before taking the median, reducing peptide ionization-efficiency bias; `top3` (Hi3) averages the 3 most intense peptides per sample; `median` and linear `sum` are available for sensitivity checks. Require `min_peptides >= 2` for robust quantification.

## 3. Filtering, Normalization, Imputation & Batch Correction (`prot_qc_impute`)
- **Group-aware valid-value filtering**: in MS proteomics, a protein genuinely off in control and on in treatment will have 50% overall missingness. Always prefer `filter_mode="in_at_least_one_group"` with `min_valid_frac=0.5`–`0.7` when sample metadata is available.
- **Normalization**: `median` centering (subtracting each sample's median log2 intensity and adding the global median) is the default standard for LFQ/DIA/TMT; use `quantile` only when intensity distributions differ strongly in shape across runs.
- **Imputation**:
  - `minprob` (Perseus-style left-censored Gaussian, `downshift=1.8`, `width=0.3`): best for LFQ/DIA where missing values are predominantly **MNAR** (below limit of detection). Caveat: left-censored imputation injects synthetic low-variance values into missing groups, which can inflate apparent fold-changes or t-statistics for all-or-nothing proteins — always inspect per-group detection rates before interpreting imputed-only hits.
  - `knn` (`knn_k=5`): best for TMT or shallow **MAR** missingness where dropouts are intensity-independent.
  - `none`: use when missingness is < 2% or when you prefer complete-case testing.
- **Batch correction**: parametric Empirical Bayes **ComBat** (Johnson et al., 2007; `--batch_col`, default `--batch_method auto`) protects biological `group_col` while shrinking batch location/scale parameters. **Never** run ComBat when `prot_inspect` flags `batch_collinearity.confounded: true` — batch and condition are mathematically inseparable.

## 4. Differential Abundance (`prot_de`)
- **Empirical-Bayes moderated t-test / linear model (`moderated_t`, default)**: borrows variance information across all quantified proteins (Smyth 2004 limma framework), stabilizing small-n proteomics comparisons (`n = 3–6` per group). Pass `--covariates` (continuous/categorical) and/or `--paired_col` (donor/subject fixed effects) when needed; avoid including time-invariant subject covariates alongside `--paired_col` (rank-deficient design).
- **Welch t-test (`welch`)** or **Mann-Whitney U (`mannwhitney`)**: available for sensitivity checks or large-n non-normal cohorts (uses paired t-test / Wilcoxon signed-rank when `--paired_col` is supplied).
- Always inspect volcano and MA plots for global intensity-dependent bias before interpreting hits.

## 5. PTM / Phosphoproteomics (`prot_ptm`)
- A 2-fold increase in a phosphosite on a protein whose total abundance also doubled is **not** a stoichiometry change. Whenever a matched total-protein matrix exists, pass `--protein_matrix` so `prot_ptm` computes `site_log2 - protein_log2` before differential testing.
- **KSEA**: aggregates site-level log2FCs for each kinase's known substrates into a z-score `(mean_sub - mean_all) * sqrt(m) / sd_all` with two-sided p-value and BH FDR. Treat KSEA scores with `m < 3` substrates as unreliable. **Coverage bias caveat**: curated enzyme-substrate databases (e.g., OmniPath) heavily over-represent well-studied kinases (CDK1/2, MAPK1/3, AKT1, CSNK2A1) and under-annotate dark kinases; because the z-score scales with `sqrt(m)`, absence of a kinase from KSEA hits does not rule out its biological activity.

## 6. Pathway Enrichment (`prot_enrichment`) & Co-Abundance (`prot_network`)
- **ORA background red line**: MS proteomics detects ~3,000–9,000 proteins, heavily biased toward abundant/soluble proteins. Testing against a 20,000-gene genome inflates false positives (ribosome, metabolism, cytoskeleton). Always pass the full `prot_de` table so the detected proteome serves as the universe.
- **GSEA**: threshold-free complement to ORA; ranks all quantified proteins by `stat` (falling back to signed `-log10(pvalue)`).
- **Co-abundance network**: Spearman correlation across top variable/regulated proteins identifies co-regulated modules and hub proteins (`strength = sum(|r|)` over significant edges). **Co-abundance ≠ physical PPI**: edges capture statistical co-variation across samples (co-regulation, shared complex stoichiometry, or residual sample/cell-type structure), not verified physical protein-protein binding.
