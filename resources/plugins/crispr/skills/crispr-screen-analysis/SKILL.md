---
name: crispr-screen-analysis
description: >-
  Audit pooled CRISPR screen count matrices (Gini index, zero-count fraction,
  replicate correlation, DESeq size factors), call depleted/enriched genes via
  MAGeCK-style alpha-RRA, and detect synthetic-lethal/chemogenetic drug
  interactions via DrugZ.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Crispr
---

# Role & Scope

Audit pooled CRISPR screen count matrices (Gini index, zero-count fraction, replicate correlation, DESeq size factors), call depleted/enriched genes via MAGeCK-style alpha-RRA, and detect synthetic-lethal/chemogenetic drug interactions via DrugZ. Full CLI flags and defaults live in [tools.yaml](tools.yaml). Raw pooled-screen FASTQ preprocessing, MAGeCK counting/RRA/MLE, BAGEL2, and CRISPRcleanR belong in the upstream `nf-core/workflows/crisprseq` v2.3.0 wrapper (`--analysis screening`; fetch public cohorts via `local/modules/sra-fastq-fetch --target_pipeline crisprseq`).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `crispr_screen_qc.py` | Audit pooled CRISPR screen count quality with Gini index, zero-count fraction, replicate correlation, and NNMD/ROC-AUC | [Usage](#crispr_screen_qcpy) |
| `crispr_screen_hits.py` | Call depleted and enriched gene hits from pooled CRISPR counts via RRA/permutation FDR and control-sgRNA normalization | [Usage](#crispr_screen_hitspy) |
| `crispr_drugz.py` | Run Collimore & Hart (2019) DrugZ chemogenetic screen analysis to identify synthetic-lethal sensitizers and suppressors | [Usage](#crispr_drugzpy) |
| `crispr_genetic_interaction.py` | Run combinatorial dual-guide CRISPR genetic interaction & synthetic lethality analysis (Horlbeck 2018 / Shen 2017 quadratic/additive expected model + moderated t-test) | [Usage](#crispr_genetic_interactionpy) |

---

## `crispr_screen_qc.py`

### When to Use
- Evaluate pooled CRISPR screen raw count matrix quality (compatible with mageck count .count.txt and generic TSV/CSV), reporting median reads per sgRNA, zero-dropout %, Lorenz Gini index, DESeq median-of-ratios size factors, sample Pearson correlation & PCA, and essential vs nonessential NNMD & ROC-AUC when control gene lists are provided.

### How to Use
```bash
python ./scripts/crispr_screen_qc.py \
  --counts <counts> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `crispr_screen_hits.py`

### When to Use
- Call positive (enrichment) and negative (depletion) selection gene hits from a pooled CRISPR sgRNA count matrix using count normalization, moderated sgRNA variance z-scores, MAGeCK-inspired alpha-RRA scoring, seeded sgRNA-multiplicity permutation p-values, and BH FDR.

### How to Use
```bash
python ./scripts/crispr_screen_hits.py \
  --counts <counts> \
  --treatment_cols <treatment_cols> \
  --control_cols <control_cols> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `crispr_drugz.py`

### When to Use
- Chemogenetic drug-vs-vehicle pooled CRISPR screen analysis implementing the Collimore & Hart (2019) DrugZ algorithm: 10M RPM normalization, abundance-ordered empirical-Bayes monotonic sliding-window variance estimation, paired/unpaired replicate z-scores, gene-level sumZ/normZ, and BH FDR for synthetic-lethal sensitizers and drug-resistance suppressors.

### How to Use
```bash
python ./scripts/crispr_drugz.py \
  --counts <counts> \
  --drug_cols <drug_cols> \
  --control_cols <control_cols> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Always run `crispr_screen_qc.py` first to check Gini index (<0.1 for plasmid, <0.2–0.3 for endpoint) and dropout rates before hit calling.
- Include non-targeting control sgRNAs when available to calibrate null distributions in `crispr_screen_hits.py` and `crispr_drugz.py`.
