---
name: methylation-dmr
description: >-
  Differential DNA methylation, cell-type deconvolution, EWAS, and epigenetic
  clock modeling on beta/M-value matrices: empirical-Bayes DMC/DMR calling
  (meth_dmr.R), reference-based RPC/Houseman-CP/CBS cell deconvolution
  (meth_deconv.R), continuous/binary EWAS with lambda_GC & Manhattan/QQ plots
  (meth_ewas.R), and Horvath/linear epigenetic clock & IEAA analysis
  (meth_clock.R). Use after methylation-preprocess QC.
phi:
  environment: plugin:methylation
  tools: ./tools.yaml
  attachTo:
    - Methylation
---

# Role & Scope

Perform statistical DNA methylation modeling on QC-verified $\beta$-value or $M$-value matrices:
- **Cell-type deconvolution (`meth_deconv.R`)**: RPC (Huber robust regression), Houseman Constrained Projection QP (`quadprog`), or `EpiDISH` CBS, outputting `cell_fractions.tsv` and `metadata_with_cell_fractions.tsv` for confounder adjustment.
- **DMC & DMR calling (`meth_dmr.R`)**: `limma` empirical-Bayes moderated linear regression on logit $M$-values, exact biological $\Delta\beta$ filtering, and coordinate-aware Stouffer-Z DMR aggregation.
- **Epigenome-Wide Association Study (`meth_ewas.R`)**: continuous or binary trait modeling with covariates, genomic inflation factor ($\lambda_{\text{GC}}$), genomic-control p-values, and 2-panel Manhattan + QQ plots.
- **Epigenetic clock & age acceleration (`meth_clock.R`)**: Horvath 2013 piecewise log-linear or linear (Hannum/PhenoAge/custom) epigenetic age, `AgeAccelResid`, and cell-adjusted `IEAA`.

Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run these scripts directly from the plugin for standard analyses. For custom interaction formulas or standalone project scripts, copy the target `scripts/meth_*.R` + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `meth_deconv.R` | Reference-based cell-type deconvolution (`RPC` / `CP` / `CBS`) + reconstruction QC | [Usage](#meth_deconvr) |
| `meth_dmr.R` | Moderated $M$-value DMC testing + $|\Delta\beta|$ filtering + coordinate-based Stouffer-Z DMR calling | [Usage](#meth_dmrr) |
| `meth_ewas.R` | Continuous/binary trait EWAS + $\lambda_{\text{GC}}$ / GC correction + Manhattan & QQ plots | [Usage](#meth_ewasr) |
| `meth_clock.R` | Horvath/linear epigenetic age + `AgeAccelResid` / `IEAA` + calibration plots | [Usage](#meth_clockr) |
| `meth_eqtm.R` | Covariate-adjusted cis-eQTM analysis linking DNA methylation to cis gene expression | [Usage](#meth_eqtmr) |

---

## `meth_deconv.R`

### When to Use
- Run on whole blood or bulk solid-tissue $\beta$-matrices **before** `meth_dmr.R` or `meth_ewas.R` to quantify cellular heterogeneity and generate `metadata_with_cell_fractions.tsv`.
- Supply `--ref_matrix` (CpG × cell-type centroids) or rely on built-in `EpiDISH` panels (`--ref_panel blood | blood_12 | epi_fib_ic | breast`).

### How to Use
```bash
Rscript ./scripts/meth_deconv.R \
  --matrix results/merged/beta_matrix.tsv \
  --ref_panel blood --method RPC \
  --metadata data/samples.tsv --group_col condition \
  --output_dir results/deconv
```

---

## `meth_dmr.R`

### When to Use
- Run after `meth_qc.R` (and `meth_deconv.R` for bulk tissues) with $\ge 2$ biological replicates per group (`--case` vs `--control`).
- Pass `--covariates` (e.g. `age,sex,batch,Neutro,CD4T`) whenever biological, technical, or cell-composition confounders exist.
- Pass `--probe_coords` (`probe_id, chrom, pos` or 4-column BED) when input rows are Illumina `cg*` probe IDs rather than `chr:pos` coordinates so DMR merging can run.

### How to Use
```bash
Rscript ./scripts/meth_dmr.R \
  --matrix results/merged/beta_matrix.tsv \
  --metadata results/deconv/metadata_with_cell_fractions.tsv \
  --group_col condition \
  --case Tumor --control Normal \
  --covariates age,sex \
  --delta_beta 0.15 --fdr_cutoff 0.05 \
  --max_dist 500 --min_cpgs 3 \
  --output_dir results/dmr
```

---

## `meth_ewas.R`

### When to Use
- Run when testing a **continuous exposure/phenotype** (BMI, age, blood pressure, toxin level) or a **binary trait** across a cohort while checking genomic inflation ($\lambda_{\text{GC}}$).
- Always inspect `lambda_gc` in `ewas_summary.tsv` and the QQ plot before interpreting hits; if $\lambda_{\text{GC}} > 1.15$, add cell fractions / batch covariates first and evaluate `--gc_correct true`.

### How to Use
```bash
Rscript ./scripts/meth_ewas.R \
  --matrix results/merged/beta_matrix.tsv \
  --metadata results/deconv/metadata_with_cell_fractions.tsv \
  --trait_col bmi --trait_type continuous \
  --covariates age,sex,Neutro,CD4T,Mono \
  --probe_coords data/epic_coords.tsv \
  --output_dir results/ewas
```

---

## `meth_clock.R`

### When to Use
- Run when estimating epigenetic age (`dnam_age`) and testing accelerated aging (`age_accel_resid`, `ieaa`) from a $\beta$-matrix and a clock coefficient table (`cpg_id, weight`, optional `(Intercept)` and `ref_beta`).
- Use `--transform horvath` for Horvath 2013 pan-tissue / SkinBlood clocks (`adult_age = 20`) and `--transform linear` for Hannum 2013, PhenoAge (Levine 2018), or custom linear clocks.

### How to Use
```bash
Rscript ./scripts/meth_clock.R \
  --matrix results/merged/beta_matrix.tsv \
  --clock_coeffs data/horvath2013_coeffs.tsv \
  --transform horvath \
  --metadata results/deconv/metadata_with_cell_fractions.tsv \
  --age_col age --group_col condition \
  --covariates Neutro,CD4T,CD8T,NK,B \
  --output_dir results/clock
```

---

## `meth_eqtm.R`

### When to Use
- Run when matched DNA methylation and normalized gene expression matrices are available across shared samples ($\ge 6$) to identify functional cis-eQTMs (e.g., promoter hypermethylation silencing vs gene-body activation) adjusted for covariates (`--covariates`).
- Supply either an explicit `--pair_map` (`cpg_id, gene_id`) or coordinate tables (`--gene_coords` + `--cpg_coords` or `chr:pos` CpG IDs) with `--cis_window`.

### How to Use
```bash
Rscript ./scripts/meth_eqtm.R \
  --meth_matrix results/merged/beta_matrix.tsv \
  --expr_matrix data/rna_vst.tsv \
  --pair_map data/cis_pairs.tsv \
  --metadata data/samples.tsv --covariates age,sex \
  --output_dir results/eqtm
```

---

# Pitfalls & Troubleshooting

- **Choosing `--delta_beta`**: Use `0.15–0.20` for tumor-vs-normal WGBS/EPIC contrasts, `0.10–0.15` for RRBS or cell-line perturbations, and `0.03–0.05` for subtle peripheral blood EWAS (always adjusting for age, sex, and cell composition).
- **Cell-composition collinearity**: Because cell fractions sum to 1, drop 1 reference cell type (e.g., omit the largest or smallest fraction) when passing cell proportions as `--covariates` to `meth_dmr.R`, `meth_ewas.R`, or `meth_clock.R` to avoid exact linear rank deficiency.
- **Clock probe coverage**: Check `coverage_frac` in `clock_summary.tsv`; if `< 0.80` (e.g., RRBS or sparse WGBS missing array CpGs), epigenetic age estimates will show systematic offset and should be interpreted cautiously.
- **Stouffer-Z spatial correlation caveat**: Adjacent CpGs within 500 bp are positively co-methylated, so unadjusted Stouffer $p$-values can be anti-conservative relative to autocorrelation-corrected callers (`comb-p`, `DMRcate`); always pair `fdr` with `|mean_delta_beta| >= delta_beta` and `n_cpgs >= 3`.
