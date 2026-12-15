---
name: rnaseq-de-enrichment
description: >-
  Run scale-aware bulk RNA-seq and microarray differential expression (DESeq2,
  edgeR, limma-voom, limma-trend for FPKM/TPM, limma + quantile for microarray),
  multi-contrast DEG comparison, MSigDB/WikiPathways/CollecTRI gene-set export,
  explicit-universe ORA (clusterProfiler), threshold-free GSEA (fgsea), and
  sample-level GSVA/ssGSEA pathway scoring. Use when computing DEGs or
  interpreting pathway enrichment.
phi:
  environment: plugin:bulk-rna-seq
  tools: ./tools.yaml
  attachTo:
    - BulkRnaSeq
---

# Role & Scope

Execute scale-appropriate differential expression modeling and pathway-level functional interpretation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/utility steps (e.g. `rna_fetch_genesets.R`) directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (interaction formulas such as `~ batch + genotype * treatment`, custom gene highlights on volcano plots, custom gene-set handling) or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `rna_de.R` | Scale-aware DE (`DESeq2`, `edgeR`, `limma-voom`, `limma-trend`, `limma`) + volcano/MA plots | [Usage](#rna_der) |
| `rna_compare.R` | Multi-contrast DEG overlap (shared, discordant, specific) & `log2FC` correlations | [Usage](#rna_comparer) |
| `rna_fetch_genesets.R` | Export MSigDB GMTs via `msigdbr` or cache WikiPathways / CollecTRI with SHA-256 | [Usage](#rna_fetch_genesetsr) |
| `rna_ora.R` | Explicit-universe hypergeometric ORA (`clusterProfiler::enricher`) + dotplot | [Usage](#rna_orar) |
| `rna_gsea.R` | Pre-ranked threshold-free GSEA (`fgsea::fgseaMultilevel`) + NES/enrichment plots | [Usage](#rna_gsear) |
| `rna_pathway_score.R` | Sample-level `GSVA` 2.0 (`gsva`/`ssgsea`/`zscore`/`plage`) + `limma` group test | [Usage](#rna_pathway_scorer) |
| `rna_timecourse.R` | Longitudinal natural cubic spline time-course (`edgeR` QLF / `limma` omnibus F-test for single-series or `group * ns(time, df)` interaction) + Z-scored k-means trajectory clustering | [Usage](#rna_timecourser) |

---

## `rna_de.R`

### When to Use
- Match `--input_type` and `--method` strictly to the **verified** expression scale (if provenance is unknown, pause and ask):
  - **Raw counts** (`--input_type counts`) → `deseq2` (default, `--lfc_shrink ashr`), `edger`, or `limma_voom`.
  - **FPKM / TPM / CPM** (`--input_type fpkm|tpm|cpm`) → `limma_trend` (auto `log2(x+1)`; count models are hard-blocked).
  - **Microarray / log expression** (`--input_type microarray|log_expr`) → `limma` (+ `--normalize quantile` if unnormalized).
- Pass known batch/donor/sex confounders via `--covariates` rather than running DE on ComBat output.

### How to Use
```bash
# Raw counts -> DESeq2 + ashr shrinkage
Rscript ./scripts/rna_de.R \
  --input results/counts_symbol.tsv --metadata data/samplesheet.tsv \
  --group_col condition --case Tumor --control Normal --covariates batch \
  --input_type counts --method deseq2 --lfc_shrink ashr \
  --log2fc 1.0 --padj 0.05 --output_dir results/de_deseq2

# TPM / FPKM -> limma-trend
Rscript ./scripts/rna_de.R \
  --input data/tcga_tpm.tsv --metadata data/clinical.tsv \
  --group_col group --case High --control Low \
  --input_type tpm --method limma_trend --output_dir results/de_tpm

# Microarray -> limma + quantile normalization
Rscript ./scripts/rna_de.R \
  --input results/geo_import/expression_matrix.tsv \
  --metadata results/geo_import/sample_metadata.tsv \
  --group_col condition --case Disease --control Control \
  --input_type microarray --method limma --normalize quantile \
  --output_dir results/de_microarray
```
Verify `de-results.tsv`, `de-significant.tsv`, `normalized-counts.tsv`, `volcano.png`, `ma-plot.png`, and exact up/down counts in stdout JSON.

---

## `rna_compare.R`

### When to Use
- You have two or more DE result tables (e.g. DrugA vs DrugB, two cohorts, or two timepoints) and need shared up/down DEGs, discordant genes, contrast-specific genes, and pairwise `log2FC` correlations.

### How to Use
```bash
Rscript ./scripts/rna_compare.R \
  --inputs DrugA=results/de_drugA/de-results.tsv \
  --inputs DrugB=results/de_drugB/de-results.tsv \
  --log2fc 1.0 --padj 0.05 \
  --output_dir results/de_compare
```
Verify overlap tables and correlation metrics in stdout JSON.

---

## `rna_fetch_genesets.R`

### When to Use
- Local `.gmt` gene sets (for ORA/GSEA/GSVA) or CollecTRI TF network (for `rna_regulon.R`) are not yet present in the project.
- Supports `hallmark`, `reactome`, `kegg_medicus`, `go_bp`, `go_mf`, `go_cc`, `celltype`, `wikipathways`, and `collectri`.

### How to Use
```bash
Rscript ./scripts/rna_fetch_genesets.R \
  --collection hallmark --species human \
  --output_dir references/genesets
```
Verify cached `.gmt`/`.tsv` path and SHA-256 digest in stdout JSON.

---

## `rna_ora.R`

### When to Use
- Testing over-representation of discrete up/down DEGs against pathway gene sets.
- Always pass the **full unfiltered DE table** (`--de_table`) or an explicit `--background` of expressed genes — never an unstated genome-wide default.

### How to Use
```bash
Rscript ./scripts/rna_ora.R \
  --de_table results/de_deseq2/de-results.tsv \
  --gmt references/genesets/hallmark_human.gmt \
  --direction up --log2fc 1.0 --padj 0.05 \
  --output_dir results/ora_up
```
Verify `ora-results.tsv`, `ora-dotplot.png`, background universe size, and significant pathway count in stdout JSON.

---

## `rna_gsea.R`

### When to Use
- Detecting coordinated pathway shifts without arbitrary fold-change/p-value cutoffs (especially recommended for small-n perturbation studies).
- Always pass the **full unfiltered DE table**; never pre-filter to `padj < 0.05`.

### How to Use
```bash
Rscript ./scripts/rna_gsea.R \
  --de_table results/de_deseq2/de-results.tsv \
  --gmt references/genesets/hallmark_human.gmt \
  --rank_by stat --fdr 0.25 --seed 42 \
  --output_dir results/gsea_hallmark
```
Verify `gsea-results.tsv`, `gsea-curves.png`, and top leading-edge pathways in stdout JSON.

---

## `rna_pathway_score.R`

### When to Use
- You need per-sample pathway activity scores for heatmaps, subtype profiling, or clinical trait correlation.
- Supply `--metadata` and `--group_col` to automatically run `limma` differential pathway testing.

### How to Use
```bash
Rscript ./scripts/rna_pathway_score.R \
  --input results/batch_corrected/batch_corrected_log_expr.tsv \
  --gmt references/genesets/hallmark_human.gmt \
  --method ssgsea \
  --metadata data/samplesheet.tsv --group_col condition \
  --output_dir results/pathway_ssgsea
```
Verify `pathway-scores.tsv`, `pathway-group-tests.tsv`, and `pathway-heatmap.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **`DESeq2`/`edgeR`/`limma-voom` rejected on FPKM/TPM**: `rna_de.R` hard-blocks count models on non-count matrices. Switch to `--input_type tpm --method limma_trend` (or obtain raw counts upstream).
- **Empty DEGs despite visible PCA separation**: Check contrast level spelling (`--case` / `--control` are case-sensitive), verify no batch covariate is missing (`--covariates batch`), and inspect whether `n < 3` per group caused underpowered Wald/QLF p-values.
- **ORA returns 0 enriched pathways**: Often caused by ID mismatch (Ensembl IDs in DE table vs gene symbols in GMT — run `rna_id_map.R` first) or overly strict cutoffs (`--log2fc`/`--padj`); try `rna_gsea.R` on the full unfiltered DE table.
- **Mixing up and down DEGs in ORA**: `--direction all` dilutes directional biological pathways; run `--direction up` and `--direction down` separately.
- **GSEA `fgsea` ties / `NA` p-values**: Ensure the input DE table is unfiltered, deduplicated to unique gene symbols, and ranked by `--rank_by stat` (Wald `stat` / limma `t`) rather than raw `log2FC` which inflates noisy low-count genes.
- **GSVA 2.0 API differences**: `rna_pathway_score.R` uses GSVA 2.0 parameter objects (`gsvaParam`/`ssgseaParam`); if running on raw counts, it auto-converts to `log2(CPM+1)` via `edgeR`, and requires gene symbols matching the GMT.
