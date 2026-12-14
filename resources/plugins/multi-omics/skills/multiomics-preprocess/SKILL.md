---
name: multiomics-preprocess
description: >-
  Audit two or more omics feature x sample matrices for shared sample
  intersection, TCGA barcode prefix mismatches, missingness, value scales, and
  feature overlap; and integrate transcriptome-proteome DE tables (9-quadrant
  regulatory concordance) and matched matrices (gene-wise Spearman correlation
  + BH FDR). Use at the start of any downstream multi-omics study.
phi:
  environment: plugin:multi-omics
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Focus strictly on **downstream** multi-omics cohort alignment and two-block transcriptome–proteome concordance in R (`plugin:multi-omics`). Full CLI flags live in [tools.yaml](tools.yaml).

> **Heavy Upstream Analysis Boundary (Use Wrappers)**: Do **not** process raw sequencing reads (`FASTQ`/`BAM`), raw LC-MS spectra, or raw methylation arrays inside this plugin. Route upstream quantification to Nextflow wrappers first (`nf-core/workflows/rna-seq`, `nf-core/workflows/quantms`, `nf-core/workflows/methylseq`, `nf-core/workflows/sarek`, `nf-core/workflows/mag`, `nf-core/workflows/ampliseq`), and run single-omics QC/DE in their respective domain plugins before entering `multi-omics`.

**Workspace rule**: Run scripts directly from the plugin for standard audits and RNA–protein concordance. Whenever you need custom barcode harmonization, custom ID mapping, or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mo_inspect.R` | Audit 2+ omics matrices & metadata for shared samples, barcode hints, scales & feature overlap | [Usage](#mo_inspectr) |
| `mo_rna_protein.R` | RNA–protein 9-quadrant DE concordance + across-sample per-gene Spearman correlation & BH FDR | [Usage](#mo_rna_proteinr) |

---

## `mo_inspect.R`

### When to Use
- Always run first before any sample-level integration (`mo_pair_assoc.R`, `mo_factor_integration.R`, `mo_diablo.R`, `mo_subtype.R`) to verify `n_shared_samples`, `modalities[*].inferred_scale`, `barcode_prefix_hint`, and per-group sample counts.
- If cohorts have **partial/missing views** (low complete-case intersection but large union), route to the heavy **`local/modules/mofa2-train`** wrapper instead of dropping half the cohort.

### How to Use
```bash
Rscript ./scripts/mo_inspect.R \
  --matrices rna=data/rna_norm.tsv,protein=data/prot_log2.tsv,microbiome=data/taxa_rel.tsv \
  --metadata data/samples.tsv \
  --group_col group \
  --output_dir results/audit
```
Verify `n_shared_samples >= 6` and check whether any block is flagged as `raw_counts` or `relative_compositional`.

---

## `mo_rna_protein.R`

### When to Use
- Run when comparing bulk RNA-seq and proteomics DE tables (`--rna_de` + `--prot_de`) for 9-quadrant regulatory classification (`concordant_up/down`, `rna_only_*_buffered`, `protein_only_*_post_tx`, `discordant_*`) and/or matched sample matrices (`--rna_matrix` + `--prot_matrix`) for across-sample gene-wise Spearman correlation.
- Supply `--gene_map` when protein IDs (e.g. UniProt accessions) differ from RNA gene symbols.

### How to Use
```bash
Rscript ./scripts/mo_rna_protein.R \
  --rna_de results/rna/de_results.tsv \
  --prot_de results/prot/de_results.tsv \
  --rna_matrix data/rna_norm.tsv \
  --prot_matrix data/prot_log2.tsv \
  --rna_fc_cutoff 1.0 --prot_fc_cutoff 0.585 --fdr_cutoff 0.05 \
  --output_dir results/rna_protein
```
Inspect `de_concordance.quadrant_counts`, `sample_level_correlation.median_spearman_r`, `nine-quadrant.png`, and `genewise-cor-hist.png`.

---

# Pitfalls & Troubleshooting

- **Zero shared samples due to barcode format**: If `mo_inspect.R` reports `barcode_prefix_hint` (e.g. `TCGA-XX-YYYY-01A` vs `TCGA-XX-YYYY`), harmonize sample IDs in a workspace copy before proceeding.
- **Buffering vs technical mismatch**: Non-concordant quadrants (`rna_only_*_buffered`, `protein_only_*_post_tx`, `discordant_*`) can reflect TMT ratio compression, proteomics missingness/power asymmetry, or isoform-specific peptide mismatch—not only true translational buffering.
- **Protein FC threshold**: Protein fold changes are compressed relative to mRNA; the default `--prot_fc_cutoff 0.585` (1.5-fold) vs `--rna_fc_cutoff 1.0` (2-fold) accounts for this dynamic-range difference.
