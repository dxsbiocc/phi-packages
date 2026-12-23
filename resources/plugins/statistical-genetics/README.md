# statistical-genetics · 1.0.0

Statistical genetics, GWAS summary-statistics harmonization, LD Score Regression,
multi-causal SuSiE-RSS fine-mapping, cross-cohort meta-analysis, and polygenic
risk score (PRS) evaluation plugin (`toolPrefix: gwas`, agent
`StatisticalGenetics`) running in the shared locked `uv` Python environment
(`phi:base@1`: Python 3.14 + `pandas`/`numpy`/`scipy`/`scikit-learn`/`matplotlib`).

All code in `plugin:statistical-genetics` is 100% original MIT-licensed Python.


## Architecture (v1.0.0)

Organized into focused skills with shared helpers in `lib/` and declarative `tools.yaml` manifests:

- **`gwas-preprocess-meta`** — Harmonize GWAS summary statistics (effect/other alleles, build, Z-scores, SE/P consistency, MAF filters) and perform multi-cohort GWAS meta-analysis QC with genomic inflation (lambda_GC), Cochran's Q, and I^2 heterogeneity (`tools.yaml`: `sumstats_harmonize`, `meta_qc`).
- **`gwas-heritability-finemap`** — Interpret LDSC SNP-heritability (`h2`), attenuation ratio, and cross-trait genetic correlation (`rg`) tables, and compute Bayesian locus fine-mapping PIPs and 95% credible sets (`tools.yaml`: `ldsc_interpret`, `finemap`).
- **`gwas-prs`** — Evaluate polygenic risk scores (PRS) against binary or quantitative phenotypes (incremental R^2/Nagelkerke R^2, AUC, decile odds ratios, calibration, and ancestry-stratified portability) (`tools.yaml`: `prs_eval`).

## Division of Work: Upstream Wrappers, `gwas_*` Tools, and Downstream `mendelian-randomization` (`mr_*`)

| Stage / Task | Upstream `nf-core` Wrapper | Deterministic Local Tool (`plugin:statistical-genetics`) | Downstream `mendelian-randomization` (`plugin:mendelian-randomization`) |
| --- | --- | --- | --- |
| Genotype QC, PCA, MAF/HWE filtering & LD matrix computation | `nf-core/modules/plink2-filter`, `nf-core/modules/plink2-pca`, `nf-core/modules/plink2-score` | — | — |
| Whole-genome mixed-model association (quantitative & binary) | `nf-core/modules/regenie-step1`, `nf-core/modules/regenie-step2` | — | — |
| GREML SNP heritability, COJO conditional & fastGWA | `nf-core/modules/gcta-fastgwa` | — | — |
| Genotype phasing & imputation (large biobanks / reference panels) | `nf-core/modules/shapeit5-phasecommon`, `nf-core/modules/beagle5-beagle` | — | — |
| GWAS summary-stat harmonization, $\lambda_{\text{GC}}/\lambda_{1000}$, lead clumping | — | `gwas_sumstats_harmonize` | — |
| Univariate & cross-trait bivariate LD Score Regression ($h^2$, intercept, $r_g$) | — | `gwas_ldsc_interpret` | — |
| Multi-causal SuSiE-RSS / Wakefield ABF fine-mapping & 95% credible sets | — | `gwas_finemap` | — |
| Multi-cohort allele alignment, EAF QC, FE-IVW & RE-DL meta-analysis ($Q$, $I^2$) | — | `gwas_meta_qc` | — |
| PRS incremental $\Delta R^2$/AUC/C-index & quantile risk stratification | — | `gwas_prs_eval` | — |
| Two-sample Mendelian Randomization (IVW/Egger/Median) & cis-coloc (`PP.H4`) | — | — | `mr_harmonize`, `mr_estimate`, `mr_coloc` |

## Tools (`gwas_*`)

- `gwas_sumstats_harmonize`: Standardizes PLINK2, REGENIE, SAIGE, BOLT-LMM, and GWAS Catalog summary tables (`BETA`, `OR -> ln(OR)`, `LOG10P -> P`, `Z`, `N_EFF`), enforces IUPAC alleles & `SE > 0`, applies `min_maf`/`min_info` QC, computes $\lambda_{\text{GC}}$ and $\lambda_{1000}$, extracts distance-clumped lead loci, and renders a 2-panel Manhattan + QQ figure.
- `gwas_ldsc_interpret`: Runs Bulik-Sullivan (2015) heteroscedasticity-weighted univariate and bivariate LD Score Regression with genomic block jackknife SEs, estimating observed/liability $h^2$, LDSC intercept, attenuation ratio, and cross-trait genetic correlation $r_g$.
- `gwas_finemap`: Runs SuSiE-RSS Iterative Bayesian Stepwise Selection on summary $Z$-scores and regularized LD $\tilde{R} = (1-\lambda)R + \lambda I$ (or Wakefield ABF $L=1$ when `ld_matrix` is omitted), reporting per-SNP PIPs and purity-filtered 95% credible sets.
- `gwas_meta_qc`: Aligns alleles across $\ge 2$ GWAS cohorts (with strand-flip and EAF-discordance QC), runs Fixed-Effect IVW and DerSimonian-Laird Random-Effects meta-analysis, computes Cochran's $Q$, $I^2$, and direction strings, and renders heterogeneity/EAF diagnostic plots.
- `gwas_prs_eval`: Evaluates standardized `prs_z` across binary, quantitative, or time-to-event Cox PH outcomes, comparing Clinical Covariates Only vs Covariates + PRS ($\Delta R^2$, Nagelkerke/liability $\Delta R^2$, LRT $P$, $\Delta\text{AUC}$ / $\Delta\text{C-index}$) and estimating OR/HR across PRS quantiles vs the `Middle 40-60%` reference.
