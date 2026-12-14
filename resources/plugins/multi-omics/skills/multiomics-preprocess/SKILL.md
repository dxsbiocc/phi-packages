---
name: multiomics-preprocess
description: >-
  Audit two or more omics feature x sample matrices for shared sample
  intersection, TCGA barcode prefix mismatches, missingness, value scales, and
  feature overlap; and integrate transcriptome-proteome DE tables (9-quadrant
  regulatory concordance: buffering vs post-transcriptional regulation) and
  matched expression/abundance matrices (across-sample gene-wise Spearman
  correlation + BH FDR). Use at the start of any multi-omics study or for
  RNA-protein concordance.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Inspect multi-block cohort alignment and modality scales, and perform transcriptome–proteome 9-quadrant differential concordance and matched-sample gene-wise correlation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run `mo_inspect.py` and `mo_rna_protein.py` directly from the plugin for standard audits and RNA–protein analyses. Whenever you need custom barcode harmonization, custom ID mapping logic, or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mo_inspect.py` | Audit 2+ omics matrices & metadata for shared samples, barcode hints, scales & feature overlap | [Usage](#mo_inspectpy) |
| `mo_rna_protein.py` | RNA–protein 9-quadrant DE concordance + across-sample per-gene Spearman correlation & BH FDR | [Usage](#mo_rna_proteinpy) |

---

## `mo_inspect.py`

### When to Use
- Always run first before any sample-level integration (`mo_pair_assoc.py`, `mo_factor_integration.py`, `mo_subtype.py`) to verify `n_shared_samples`, `modalities[*].inferred_scale`, `barcode_prefix_hint`, and per-group sample counts.

### How to Use
```bash
python ./scripts/mo_inspect.py \
  --matrices rna=data/rna_norm.tsv protein=data/prot_log2.tsv microbiome=data/taxa_rel.tsv \
  --metadata data/samples.tsv \
  --group_col group
```
Verify `n_shared_samples >= 6` and check whether any block is flagged as `raw_counts` or `relative_compositional`.

---

## `mo_rna_protein.py`

### When to Use
- Run when comparing bulk RNA-seq and proteomics DE tables (`--rna_de` + `--prot_de`) for 9-quadrant regulatory classification (`concordant_up/down`, `rna_only_*_buffered`, `protein_only_*_post_tx`, `discordant_*`) and/or matched sample matrices (`--rna_matrix` + `--prot_matrix`) for across-sample gene-wise mRNA–protein Spearman correlation.
- Supply `--gene_map` when protein IDs (e.g. UniProt accessions) differ from RNA gene symbols.

### How to Use
```bash
python ./scripts/mo_rna_protein.py \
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

- **Zero shared samples due to barcode format**: If `mo_inspect.py` reports `barcode_prefix_hint` (e.g. `TCGA-XX-YYYY-01A` vs `TCGA-XX-YYYY`), harmonize sample IDs in a workspace copy before proceeding.
- **Low across-sample mRNA–protein correlation**: Invariant housekeeping genes have narrow dynamic range and low correlation; interpret median $\rho$ alongside 9-quadrant DE concordance.
- **Buffering vs technical mismatch**: Non-concordant quadrants (`rna_only_*_buffered`, `protein_only_*_post_tx`, `discordant_*`) can reflect TMT ratio compression, proteomics missingness/power asymmetry, or isoform-specific peptide vs gene-level mRNA mismatch—not only true translational buffering.
- **Protein FC threshold**: Protein fold changes are typically compressed relative to mRNA; the default `--prot_fc_cutoff 0.585` (1.5-fold) vs `--rna_fc_cutoff 1.0` (2-fold) accounts for this dynamic-range difference.
