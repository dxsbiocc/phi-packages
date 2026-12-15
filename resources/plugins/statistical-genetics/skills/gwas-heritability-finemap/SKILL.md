---
name: gwas-heritability-finemap
description: >-
  Interpret LDSC SNP-heritability (`h2`), attenuation ratio, and cross-trait
  genetic correlation (`rg`) tables, and compute Bayesian locus fine-mapping
  PIPs and 95% credible sets.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - StatisticalGenetics
---

# Role & Scope

Interpret LDSC SNP-heritability (`h2`), attenuation ratio, and cross-trait genetic correlation (`rg`) tables, and compute Bayesian locus fine-mapping PIPs and 95% credible sets. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gwas_ldsc_interpret.py` | Interpret LDSC univariate SNP-heritability, attenuation ratio, intercept confounding, and bivariate genetic correlations | [Usage](#gwas_ldsc_interpretpy) |
| `gwas_finemap.py` | Perform SuSiE-RSS multi-causal-variant fine-mapping (95% credible sets, PIPs) with Wakefield ABF fallback when LD is absent | [Usage](#gwas_finemappy) |
| `gwas_mr_coloc.py` | Run Two-Sample Mendelian Randomization (IVW, MR-Egger, Weighted Median, LOO) and Bayesian colocalization (`coloc.abf` PP.H0–PP.H4) | [Usage](#gwas_mr_colocpy) |
| `gwas_cojo.py` | Run GCTA-COJO (Yang et al. 2012) conditional and joint multiple-SNP regression (`slct`, `joint`, `cond`) from locus GWAS summary stats + LD matrix | [Usage](#gwas_cojopy) |
| `gwas_twas.py` | Run S-PrediXcan / MetaXcan (Barbeira et al. 2018) summary-statistics gene-level TWAS from GWAS summary stats, cis-eQTL weights, and reference LD | [Usage](#gwas_twaspy) |

---

## `gwas_ldsc_interpret.py`

### When to Use
- Run Bulik-Sullivan (2015) heteroscedasticity-weighted LD Score Regression with genomic block jackknife SEs to estimate observed and liability-scale h2, LDSC intercept, attenuation ratio, and optional bivariate cross-trait genetic correlation rg.

### How to Use
```bash
python ./scripts/gwas_ldsc_interpret.py \
  --trait1_sumstats <trait1_sumstats> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `gwas_finemap.py`

### When to Use
- Run SuSiE-RSS multi-causal statistical fine-mapping on single-locus summary statistics and regularized LD matrix R (or single-causal L=1 Wakefield ABF fallback when ld_matrix is omitted), outputting per-SNP PIPs, purity-filtered 95% credible sets, and a locus PIP plot.

### How to Use
```bash
python ./scripts/gwas_finemap.py \
  --locus_sumstats <locus_sumstats> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **SuSiE in-sample LD requirement**: Multi-causal-variant SuSiE-RSS fine-mapping is sensitive to mismatches between summary-statistic Z-scores and external LD matrices; verify ancestry-matched LD or fall back to single-causal Wakefield ABF when LD is unavailable.
- **LDSC intercept vs `lambda_GC`**: Distinguish true polygenicity (elevated `lambda_GC` with LDSC intercept near `1.00`) from population stratification or cryptic relatedness (LDSC intercept `> 1.05` and elevated attenuation ratio).
- **Credible-set interpretation**: A 95% credible set with many highly correlated variants (`r² > 0.9`) means statistical fine-mapping alone cannot isolate a single causal SNP—integrate functional annotation or colocalization.
