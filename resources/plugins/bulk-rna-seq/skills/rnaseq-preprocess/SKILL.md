---
name: rnaseq-preprocess
description: >-
  Import, normalize, ID-map, inspect, QC, and batch-correct bulk RNA-seq and
  microarray expression data (tximport, GEO Series Matrix & raw Affymetrix .CEL,
  online biomaRt / GTF / orgDb ID mapping, design-rank inspection, two-factor
  PCA QC, and ComBat/ComBat-seq/limma batch adjustment). Use when preparing raw
  or public expression matrices before differential expression or downstream
  modeling.
phi:
  environment: plugin:bulk-rna-seq
  tools: ./tools.yaml
  attachTo:
    - BulkRnaSeq
---

# Role & Scope

Prepare and validate bulk RNA-seq and microarray expression matrices before statistical modeling. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/diagnostic steps (e.g. `rna_inspect.R`) directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (sample filters, metadata parsing, biotype rules, PCA labels/colors) or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `rna_tximport.R` | Aggregate Salmon/kallisto transcripts to gene-level counts & TPM | [Usage](#rna_tximportr) |
| `rna_geo_import.R` | Import GEO Series Matrix or raw Affymetrix `.CEL` (RMA/MAS5 + probe collapse) | [Usage](#rna_geo_importr) |
| `rna_id_map.R` | Strip `.version`, filter biotypes & map gene IDs via online `biomaRt` / GTF / `orgDb` | [Usage](#rna_id_mapr) |
| `rna_inspect.R` | Audit matrix scale, missing/negative values, sample alignment & design rank | [Usage](#rna_inspectr) |
| `rna_qc.R` | VST/TMM normalization, two-factor PCA + scree plot, overview & correlation heatmap | [Usage](#rna_qcr) |
| `rna_batch_correct.R` | Empirical Bayes `ComBat` / `ComBat_seq` / `limma` batch adjustment | [Usage](#rna_batch_correctr) |

---

## `rna_tximport.R`

### When to Use
- Inputs are transcript-level Salmon (`quant.sf`) or kallisto (`abundance.tsv`) files.
- Use `--counts_from_abundance lengthScaledTPM` (default) when feeding gene counts to `DESeq2` or `edgeR`.

### How to Use
```bash
Rscript ./scripts/rna_tximport.R \
  --quant_dir results/salmon \
  --tx2gene references/gencode.v45.annotation.gtf.gz \
  --gene_key gene_name \
  --counts_from_abundance lengthScaledTPM \
  --output_dir results/tximport
```
Verify stdout JSON reports `gene_counts.tsv`, `gene_tpm.tsv`, and effective lengths.

---

## `rna_geo_import.R`

### When to Use
- Inputs are NCBI GEO `GSE*_series_matrix.txt(.gz)` or raw Affymetrix `.CEL(.gz)` files.
- Keep defaults: `--multi_gene_probes drop` (1-to-many probes dropped) and `--probe_collapse mean` (many-to-1 probes averaged via `limma::avereps`).
- Enable `--quantile_norm true` when array intensity distributions diverge across samples.

### How to Use
```bash
# GEO Series Matrix + GPL platform table
Rscript ./scripts/rna_geo_import.R \
  --series_matrix data/GSE12345_series_matrix.txt.gz \
  --platform_table data/GPL570.txt \
  --multi_gene_probes drop --probe_collapse mean --quantile_norm true \
  --output_dir results/geo_import

# Raw Affymetrix .CEL files (RMA normalization + chip annotation package)
Rscript ./scripts/rna_geo_import.R \
  --cel_dir data/GSE12345_RAW --cel_method rma \
  --annotation_pkg hgu133plus2.db \
  --multi_gene_probes drop --probe_collapse mean \
  --output_dir results/affy_rma
```
Verify `expression_matrix.tsv`, `sample_metadata.tsv`, and probe drop/collapse counts in stdout JSON.

---

## `rna_id_map.R`

### When to Use
- Expression matrix or DE table uses Ensembl (`ENSG`/`ENSMUSG`...), Entrez, or RefSeq IDs and needs gene symbols or biotype filtering.
- Use `--source biomart` when no local GTF is available, for non-human species, or when `--biotype` filtering is needed without downloading local annotation files.
- Collision aggregation (`--agg_method auto`): `sum` for raw counts, `max_mean` for normalized matrices, `min_pvalue` for DE tables.

### How to Use
```bash
# Online Ensembl biomaRt (zero local annotation download, multi-species + biotype filter)
Rscript ./scripts/rna_id_map.R \
  --input results/counts.tsv \
  --output results/counts_symbol.tsv \
  --source biomart --species auto --biotype protein_coding

# Local GTF mapping
Rscript ./scripts/rna_id_map.R \
  --input results/counts.tsv \
  --output results/counts_symbol.tsv \
  --gtf references/gencode.v45.annotation.gtf.gz --biotype protein_coding
```
Verify `n_mapped`, `n_unmapped`, and `n_collisions_merged` in stdout JSON.

---

## `rna_inspect.R`

### When to Use
- Always run before DE or batch correction to check sample ID alignment, missing/negative entries, observed value scale, and `~ batch + condition` design rank.
- If rank deficiency (complete batch-condition confounding) is flagged, pause and ask the user how to resolve the design before modeling.

### How to Use
```bash
Rscript ./scripts/rna_inspect.R \
  --matrix results/counts_symbol.tsv \
  --metadata data/samplesheet.tsv \
  --group_col condition --batch_col batch
```
Verify zero alignment errors and full-rank design status in stdout JSON.

---

## `rna_qc.R`

### When to Use
- Run after import/ID mapping to evaluate library sizes, expression distributions, sample-to-sample correlation outliers, and PCA clustering.
- When two experimental factors exist (e.g. `condition` + `batch` or `timepoint`), pass both `--group_col` (color) and `--shape_col` (shape) for two-factor PCA.

### How to Use
```bash
Rscript ./scripts/rna_qc.R \
  --input results/counts_symbol.tsv \
  --metadata data/samplesheet.tsv \
  --group_col condition --shape_col batch \
  --top_var 500 --min_corr_outlier 0.80 \
  --output_dir results/qc
```
Verify `pca.png`, `sample-qc-overview.png`, `sample-correlation-heatmap.png`, and any flagged outliers in stdout JSON.

---

## `rna_batch_correct.R`

### When to Use
- PCA shows a clear technical batch effect and you need a batch-adjusted matrix for **PCA, clustering, WGCNA, GSVA/ssGSEA, or TME deconvolution**.
- Never feed `ComBat` continuous log output into `DESeq2` or `edgeR`; pass `--covariates batch` to `rna_de.R` on raw counts instead.

### How to Use
```bash
Rscript ./scripts/rna_batch_correct.R \
  --input results/counts_symbol.tsv \
  --metadata data/samplesheet.tsv \
  --batch_col batch --group_col condition \
  --method combat \
  --output_dir results/batch_corrected
```
Verify PC1–5 batch variance reduction and before/after PCA plot in stdout JSON.

---

# Pitfalls & Troubleshooting

- **`biomaRt` timeout / HTTP 502**: `rna_id_map.R --source biomart` auto-retries across `www` → `useast` → `asia` in 2,000-gene chunks; if Ensembl is globally down or offline, pass `--source orgdb` (human) or `--gtf <local.gtf>`, or pin an archive via `--biomart_host https://dec2021.archive.ensembl.org`.
- **Affymetrix `.CEL` platform error (`affy` vs `oligo`)**: Newer Affymetrix ST arrays (HuGene/HTA 2.0) fail in `affy` and require `oligo::rma()`; `rna_geo_import.R` handles this automatically, but ensure the matching Bioconductor platform/annotation package is installed.
- **0% overlap between matrix columns and metadata**: Check whether sample IDs have leading `X` (R numeric column coercion), `-` vs `.` punctuation differences, or `.bam`/`.fastq` suffixes; adapt the workspace copy of the script to normalize IDs cleanly.
- **`ComBat` fails with zero-variance genes in a batch**: One batch has constant expression for some genes; `rna_batch_correct.R` filters within-batch zero-variance genes automatically, and if batch size = 1, `ComBat` cannot estimate batch variance (drop singleton batch or switch to `--method limma`).
- **Batch-condition complete confounding**: When every treated sample is in Batch 1 and every control is in Batch 2, `rna_inspect.R` flags rank deficiency; do not force batch correction (it erases the biological signal) — report the design flaw to the user immediately.
