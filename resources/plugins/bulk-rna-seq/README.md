# bulk-rna-seq · 0.9.0

End-to-end bulk RNA-seq and microarray analysis plugin (`toolPrefix: rna`, agent `BulkRnaSeq`) running in a dedicated R/Bioconductor environment (`plugin:bulk-rna-seq`, defined in `environments/r.yaml` and `environments/environment.yml`). All 19 analysis scripts use `optparse` for CLI parsing, emit a single structured JSON envelope on stdout, and render 300 DPI figures aligned with the `visualization` plugin (`ggprism` + `Qualitative.Prism`/`Safe`).

## Architecture

- **Plugin environment**: `environments/r.yaml` (phi-r, R 4.5.3 / Bioconductor 3.22) & `environments/environment.yml` (Linux conda/bioconda).
- **Shared R helpers**: `lib/_common.R` (CLI parsing, `data.table` I/O, `phikit` JSON/provenance, `visualization`-aligned theme & palettes).
- **4 Focused Skills**:
  1. **`skills/rnaseq-workflow/`** — Upstream Nextflow wrapper orchestration (`local/modules/reference-genome-fetch`, `nf-core/workflows/rna-seq`, `local/workflows/rnasplice`) and cross-stage routing.
  2. **`skills/rnaseq-preprocess/`** (`tools.yaml`, 6 scripts) — `rna_tximport.R`, `rna_geo_import.R` (GEO Series Matrix + raw Affymetrix `.CEL` RMA/MAS5, 1-to-many drop & many-to-1 `limma::avereps`), `rna_id_map.R` (online `biomaRt` + GTF + `orgDb`), `rna_inspect.R`, `rna_qc.R` (two-factor PCA + scree + overview + correlation heatmap), `rna_batch_correct.R` (`ComBat` / `ComBat_seq` / `limma`).
  3. **`skills/rnaseq-de-enrichment/`** (`tools.yaml`, 7 scripts) — `rna_de.R` (`DESeq2`/`edgeR`/`limma-voom` for raw counts, `limma-trend` for FPKM/TPM, `limma` + quantile for microarray), `rna_compare.R`, `rna_fetch_genesets.R` (`msigdbr` / WikiPathways / CollecTRI), `rna_ora.R` (`clusterProfiler`), `rna_gsea.R` (`fgsea`), `rna_pathway_score.R` (`GSVA` 2.0 + `limma`), `rna_timecourse.R` (time-course spline/LRT differential expression & temporal clustering).
  4. **`skills/rnaseq-downstream/`** (`tools.yaml`, 6 scripts) — `rna_coexpression.R` (`WGCNA`), `rna_regulon.R` (`decoupleR` ULM/MLM), `rna_tme_deconv.R` (`immunedeconv` + Yoshihara ESTIMATE purity), `rna_stemness.R` (Malta et al. *Cell* 2018 OCLR `mRNAsi` / `gelnet` / pluripotency GSVA), `rna_splicing.R` (rMATS/SUPPA2), `rna_nine_quadrant.R` (cross-omics 9-quadrant integration).
