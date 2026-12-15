# mendelian-randomization · 1.0.0

Genetic epidemiology, GWAS summary-statistics QC, Two-Sample Mendelian
Randomization (MR), and Bayesian colocalization plugin (`toolPrefix: mr`, agent
`MendelianRandomization`, private locked Python 3.13 environment `plugin:mendelian-randomization`).


## Architecture (v1.0.0)

Organized into focused skills with shared helpers in `lib/` and declarative `tools.yaml` manifests:

- **`mr-preprocess`** — Audit GWAS summary statistics, select genome-wide significant instruments with F-statistic weak-instrument checks and distance clumping, and harmonize exposure/outcome effect alleles, strands, and palindromic EAFs (`tools.yaml`: `gwas_qc`, `harmonize`).
- **`mr-causal-estimation`** — Estimate two-sample MR causal effects via IVW (random/fixed), MR-Egger (with pleiotropy intercept test), weighted median, weighted mode, Cochran's Q heterogeneity, leave-one-out diagnostics, and Steiger directionality (`tools.yaml`: `estimate`).
- **`mr-colocalization`** — Run Giambartolomei Bayesian colocalization (Wakefield ABF: PP (`tools.yaml`: `coloc`).

## Tools (`mr_*`)

- **`mr_mvmr`** (`mr-causal-estimation`): Multivariable Mendelian Randomization (MVMR) estimating direct causal effects across correlated exposures.
- **`mr_presso`** (`mr-causal-estimation`): MR-PRESSO global, outlier, and distortion tests for horizontal pleiotropy.
- **`mr_mediation`** (`mr-causal-estimation`): Two-step MR mediation analysis (indirect effect, proportion mediated, Sobel/delta SE).
- **`mr_bidirectional_steiger`** (`mr-causal-estimation`): Bidirectional MR and Steiger directionality filtering to rule out reverse causation.

1. `mr_gwas_qc` — standardize GWAS summary statistics (`BETA` or `OR -> log(OR)`,
   allele uppercase/indel cleaning), compute genomic inflation $\lambda_{\text{GC}}$,
   extract distance-clumped lead variants, and render Manhattan + QQ plots.
2. `mr_harmonize` — align exposure genetic instruments (`F >= 10`) against
   outcome GWAS alleles, resolve strand flips and palindromic `A/T`/`C/G` SNPs
   via EAF margins, and optionally apply Steiger variance-explained filtering.
3. `mr_estimate` — run multiplicative random-effects IVW, fixed-effects IVW (or
   Wald ratio for 1-SNP cis-pQTL/eQTL), MR-Egger regression + intercept
   pleiotropy test, Weighted Median, Simple/Weighted Mode, Cochran's $Q$ & $I^2$,
   residual outlier flags, Leave-One-Out sensitivity, and 4-panel MR plots.
4. `mr_coloc` — compute exact Wakefield (2009) / Giambartolomei (2014) Bayesian
   colocalization (`PP.H0`–`PP.H4`) across a shared cis locus with 95% credible
   set identification and regional mirror plots.
