---
name: rnaseq-downstream
description: >-
  Run advanced bulk RNA-seq downstream modeling and cross-omics integration:
  WGCNA co-expression modules & kME hubs, decoupleR ULM/MLM TF regulons,
  immunedeconv immune deconvolution + Yoshihara ESTIMATE tumor purity, cancer
  stemness index mRNAsi (Malta et al. Cell 2018 OCLR / gelnet / pluripotency
  GSVA), rMATS/SUPPA2 splicing harmonization, and 9-quadrant multi-omics
  integration. Use for network, regulatory, TME, stemness, splicing, or
  cross-omics analyses after preprocessing/DE.
phi:
  environment: plugin:bulk-rna-seq
  tools: ./tools.yaml
  attachTo:
    - BulkRnaSeq
---

# Role & Scope

Execute specialized downstream biological modeling on clean gene-symbol expression matrices, DE tables, or upstream splicing outputs. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run unmodified standard analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom scientific logic (custom WGCNA trait encoding, custom immune signatures, highlighted genes/quadrants, figure dimensions) or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `rna_coexpression.R` | WGCNA co-expression modules, MEs, kME hubs & module-trait correlations | [Usage](#rna_coexpressionr) |
| `rna_regulon.R` | `decoupleR` ULM / MLM / WMEAN TF & pathway regulon activity | [Usage](#rna_regulonr) |
| `rna_tme_deconv.R` | `immunedeconv` immune deconvolution + Yoshihara ESTIMATE tumor purity | [Usage](#rna_tme_deconvr) |
| `rna_stemness.R` | Cancer stemness index `mRNAsi` (Malta et al. OCLR / `gelnet` / GSVA) | [Usage](#rna_stemnessr) |
| `rna_splicing.R` | rMATS / SUPPA2 splicing harmonization & frameshift vs in-frame impact | [Usage](#rna_splicingr) |
| `rna_nine_quadrant.R` | Cross-modal 9-quadrant integration (RNA vs ATAC/ChIP/Protein/Methylation) | [Usage](#rna_nine_quadrantr) |

---

## `rna_coexpression.R`

### When to Use
- Identifying gene co-expression modules, intramodular kME hub genes, and module-trait associations.
- Requires normalized/VST/ComBat expression; if sample size < 15, warn the user that WGCNA scale-free topology is underpowered before proceeding.

### How to Use
```bash
Rscript ./scripts/rna_coexpression.R \
  --input results/batch_corrected/batch_corrected_log_expr.tsv \
  --metadata data/clinical_traits.tsv --trait_cols age,stage \
  --top_genes 3000 --network_type signed --min_module_size 20 \
  --output_dir results/wgcna
```
Verify selected soft-thresholding power, module assignments, kME hubs, and trait heatmap in stdout JSON.

---

## `rna_regulon.R`

### When to Use
- Inferring upstream transcription factor or signaling pathway drivers from either a DE table (`--input <de_results.tsv> --stat_col stat`) or an expression matrix (`--input <expr.tsv>`) with a signed prior network (e.g. CollecTRI / PROGENy).
- If CollecTRI is missing locally, export it first via `rnaseq-de-enrichment` (`rna_fetch_genesets.R --collection collectri`).

### How to Use
```bash
Rscript ./scripts/rna_regulon.R \
  --input results/de/de-results.tsv --stat_col stat \
  --network references/genesets/collectri_human.tsv \
  --method ulm --min_targets 5 \
  --output_dir results/regulon
```
Verify top active/repressed regulators (`t`-scores, FDR) and output plots in stdout JSON.

---

## `rna_tme_deconv.R`

### When to Use
- Estimating tumor immune cell infiltration (`quantiseq`, `epic`, `mcp_counter`, `xcell`, or custom `--signature_matrix` via NNLS) alongside Yoshihara ESTIMATE `StromalScore`, `ImmuneScore`, `ESTIMATEScore`, and `TumorPurity` (computed automatically).
- Prefer linear TPM with gene symbols for `quantiseq`/`epic`. Do not interpret ESTIMATE `TumorPurity` on non-tumor tissues.

### How to Use
```bash
Rscript ./scripts/rna_tme_deconv.R \
  --input data/tcga_tpm_symbol.tsv \
  --method quantiseq \
  --metadata data/clinical.tsv --group_col subtype \
  --output_dir results/tme_deconv
```
Verify immune fraction table, ESTIMATE purity table, group test p-values, and plots in stdout JSON.

---

## `rna_stemness.R`

### When to Use
- Computing cancer stemness index `mRNAsi` (scaled 0–1) across tumor samples or subtypes (auto-selected by supplied reference):
  - Malta et al. (*Cell* 2018) OCLR weight file available → pass `--weights <file>`.
  - Stem-cell training matrix available → pass `--train_expr <file>` (`gelnet` OCLR).
  - Neither available → omit both to run built-in pluripotency `GSVA`/`ssGSEA`.

### How to Use
```bash
# Pre-trained Malta et al. OCLR weights
Rscript ./scripts/rna_stemness.R \
  --input data/tcga_log2tpm.tsv \
  --weights references/malta2018_mrnasi_weights.tsv \
  --metadata data/clinical.tsv --group_col subtype \
  --output_dir results/stemness

# Built-in pluripotency GSVA fallback
Rscript ./scripts/rna_stemness.R \
  --input data/tcga_log2tpm.tsv \
  --metadata data/clinical.tsv --group_col subtype \
  --output_dir results/stemness_gsva
```
Verify `stemness-scores.tsv`, `stemness-index.png`, and group comparison statistics in stdout JSON.

---

## `rna_splicing.R`

### When to Use
- Harmonizing upstream `rnasplice` / rMATS (`*.MATS.JC.txt`) or SUPPA2 (`.dpsi`) differential splicing tables, classifying frameshift vs in-frame exon impact, and finding multi-hit genes.

### How to Use
```bash
Rscript ./scripts/rna_splicing.R \
  --splicing_inputs results/rnasplice/SE.MATS.JC.txt \
  --splicing_inputs results/rnasplice/RI.MATS.JC.txt \
  --dpsi_cutoff 0.10 --fdr_cutoff 0.05 \
  --output_dir results/splicing
```
Verify harmonized event table, frameshift counts, multi-hit genes, and `ΔPSI` volcano plot in stdout JSON.

---

## `rna_nine_quadrant.R`

### When to Use
- Integrating bulk RNA-seq DEGs with a second omics layer (ATAC-seq, ChIP-seq/CUT&Tag, proteomics, or DNA methylation) to quantify concordant vs discordant gene regulation.
- Use `--peak_agg nearest_tss` when TSS distance is available in chromatin peak tables; otherwise use `max_abs_lfc`.

### How to Use
```bash
Rscript ./scripts/rna_nine_quadrant.R \
  --rna_de results/de/de-results.tsv \
  --other_de results/proteomics/protein_de.tsv \
  --other_label Proteomics \
  --rna_lfc 1.0 --other_lfc 0.585 --peak_agg max_abs_lfc \
  --output_dir results/nine_quadrant
```
Verify quadrant gene counts, Pearson/Spearman correlations, 2×2 Fisher concordance OR/p-value, and 3×3 scatter plot in stdout JSON.

---

# Pitfalls & Troubleshooting

- **WGCNA fails to reach scale-free R² ≥ 0.80**: Common when `n < 15`, strong unremoved batch effects exist (run `rna_batch_correct.R` first), or a single biological factor dominates global variance. Either inspect sample outliers or set a reasonable manual `--power` (6–12 for signed networks) and note the caveat.
- **WGCNA returns only the `grey` module**: Too few variable genes or overly large `--min_module_size`; adjust `--top_genes` (3,000–5,000) or lower `--min_module_size` (e.g. 15–20) in your workspace script.
- **`rna_tme_deconv.R` scale sensitivity**: `quanTIseq` and `EPIC` expect **linear (non-log) TPM** with official HGNC gene symbols; feeding log2-transformed matrices distorts absolute cell fractions. For mouse cohorts, map orthologs to human symbols first or supply a mouse `--signature_matrix` for NNLS.
- **ESTIMATE `TumorPurity` on non-tumor tissues**: ESTIMATE purity formula is calibrated exclusively for solid tumors; on normal/organoid/cell-line samples, ignore `TumorPurity` and report only stromal/immune signature scores if relevant.
- **Stemness (`mRNAsi`) low gene overlap**: Malta et al. OCLR weights expect official HGNC symbols; if overlap with your matrix is low (<50%), verify ID mapping first or fall back to built-in pluripotency GSVA.
- **9-quadrant low gene overlap**: Ensure both `rna_de` and `other_de` share the same gene symbol namespace (case-matched) and check `--other_gene_col`/`--other_lfc_col`/`--other_padj_col` when integrating non-standard proteomics or methylation tables.
