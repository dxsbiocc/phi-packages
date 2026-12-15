---
name: germline-interpretation
description: >-
  Score germline variants under ACMG/AMP 2015 + ClinGen SVI evidence criteria
  and rank candidate disease genes against patient HPO phenotype profiles.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - ClinicalGermline
---

# Role & Scope

Score germline variants under ACMG/AMP 2015 + ClinGen SVI evidence criteria and rank candidate disease genes against patient HPO phenotype profiles. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `germ_acmg_prioritize.py` | Classify rare germline variants via ACMG/AMP 2015 + ClinGen Bayesian point rules and flag ACMG SF v3.2 genes | [Usage](#germ_acmg_prioritizepy) |
| `germ_phenotype_rank.py` | Rank candidate rare-disease genes by IC-weighted HPO semantic similarity, ACMG points, and inheritance fit | [Usage](#germ_phenotype_rankpy) |
| `germ_gene_burden.py` | Run cohort rare-variant gene-based collapsing burden tests (Fisher / Firth logistic with covariates) and synonymous $\lambda_{\text{GC}}$ calibration | [Usage](#germ_gene_burdenpy) |

---

## `germ_acmg_prioritize.py`

### When to Use
- Classify rare germline variants under ACMG/AMP 2015 + ClinGen Pejaver (2022) + Tavtigian (2020) Bayesian point-scale rules (PVS1, PS1/PS5, PS2, PM2_Supporting, PM3, PM4, PP3, BA1, BS1, BP4, BP7) and flag ACMG SF v3.2 actionable secondary-finding genes.

### How to Use
```bash
python ./scripts/germ_acmg_prioritize.py \
  --variants <variants> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `germ_phenotype_rank.py`

### When to Use
- Compute Information-Content-weighted HPO phenotypic similarity between patient HPO terms/symptoms and rare-disease genes, integrating ACMG points and inheritance fit into an Exomiser-inspired diagnostic score (0..100).

### How to Use
```bash
python ./scripts/germ_phenotype_rank.py \
  --variants <variants> \
  --hpo_terms <hpo_terms> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `germ_gene_burden.py`

### When to Use
- Cohort-level rare-variant gene-based collapsing burden testing (Case vs Control) with functional masks (`pLoF`, `pLoF_missense`, `synonymous` negative-control $\lambda_{\text{GC}}$ calibration), using two-sided Fisher's exact test or Firth bias-reduced penalized logistic regression when covariates are provided.

### How to Use
```bash
python ./scripts/germ_gene_burden.py \
  --variants <variants> \
  --samples <samples> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `gene_burden_results.tsv`, `burden_calibration_summary.tsv`, and `germ_gene_burden.png`.

---

# Pitfalls & Troubleshooting

- Automated ACMG/AMP point scoring is research/decision-support triage and requires board-certified clinical sign-off before patient reporting.
- Report missing functional/segregation evidence (`PS3`/`PP1`) explicitly rather than assuming benignity.
