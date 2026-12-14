---
name: gwas-preprocess-meta
description: >-
  Harmonize GWAS summary statistics (effect/other alleles, build, Z-scores,
  SE/P consistency, MAF filters) and perform multi-cohort GWAS meta-analysis
  QC with genomic inflation (lambda_GC), Cochran's Q, and I^2 heterogeneity.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - StatisticalGenetics
---

# Role & Scope

Harmonize GWAS summary statistics (effect/other alleles, build, Z-scores, SE/P consistency, MAF filters) and perform multi-cohort GWAS meta-analysis QC with genomic inflation (lambda_GC), Cochran's Q, and I^2 heterogeneity. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gwas_sumstats_harmonize.py` | Harmonize GWAS summary statistics (REGENIE/PLINK2/SAIGE/BOLT/GWAS-SSF), convert OR to log(OR), and compute lambda_GC | [Usage](#gwas_sumstats_harmonizepy) |
| `gwas_meta_qc.py` | Run inverse-variance weighted GWAS meta-analysis with Cochran's Q/I² heterogeneity, allele-flip checks, and EAF concordance | [Usage](#gwas_meta_qcpy) |

---

## `gwas_sumstats_harmonize.py`

### When to Use
- Standardize GWAS summary statistics (PLINK2, REGENIE, SAIGE, BOLT-LMM, or GWAS Catalog), convert OR/LOG10P, enforce IUPAC alleles & SE > 0, filter MAF/INFO, compute lambda_GC & lambda_1000, extract clumped lead loci, and render a 2-panel Manhattan + QQ plot.

### How to Use
```bash
python ./scripts/gwas_sumstats_harmonize.py \
  --sumstats <sumstats> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `gwas_meta_qc.py`

### When to Use
- Align alleles across >=2 GWAS cohorts, flag cross-cohort EAF outliers, run Fixed-Effect IVW and DerSimonian-Laird Random-Effects meta-analysis with Cochran's Q, I^2, and direction strings, and render heterogeneity and EAF concordance diagnostics.

### How to Use
```bash
python ./scripts/gwas_meta_qc.py \
  --cohorts <cohorts> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Genome build & allele-flip verification**: Confirm all input GWAS cohorts share the same reference build (`GRCh37` vs `GRCh38`) and verify EAF concordance after allele alignment—persistent EAF divergence flags strand flips or ancestry mismatch.
- **OR vs BETA scale conversion**: Ensure case-control `OR` tables are log-transformed (`log(OR)`) consistently with standard errors on the log-odds scale before meta-analysis.
- **Meta-analysis heterogeneity**: Inspect Cochran's `Q` and `I²` (`I² > 50%` indicates substantial inter-study heterogeneity); do not treat high-heterogeneity fixed-effect hits as homogeneous replications without investigating cohort differences.
