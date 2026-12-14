#!/usr/bin/env Rscript
# rna_pathway_score: Single-sample pathway activity scoring via Bioconductor GSVA::gsva()
# (ssGSEA / GSVA / zscore / PLAGE) with limma empirical-Bayes group testing and pheatmap visualization.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(GSVA)
  library(limma)
  library(edgeR)
  library(pheatmap)
  library(RColorBrewer)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Expression matrix TSV/CSV."),
    list(flag = "--gmt", dest = "gmt", type = "character", required = TRUE, help = "GMT gene-set file."),
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Optional sample metadata TSV/CSV."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Condition column for limma group comparison."),
    list(flag = "--method", dest = "method", type = "character", default = "gsva", help = "gsva | ssgsea | zscore | plage"),
    list(flag = "--min_set_size", dest = "min_set_size", type = "integer", default = 5L, help = "Minimum overlapping genes per pathway."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Single-sample pathway activity scoring via Bioconductor GSVA + limma."
)

mat <- read_expression_matrix(opts$input)
if (ncol(mat) < 2L) fail("rna_pathway_score requires at least 2 samples.")
val_kind <- infer_value_kind(mat)
expr_log <- to_log2_cpm(mat, val_kind)

gene_sets <- read_gmt(opts$gmt)
# Filter to sets meeting min_set_size overlap
gene_sets <- Filter(function(g) sum(g %in% rownames(expr_log)) >= as.integer(opts$min_set_size), gene_sets)
if (length(gene_sets) == 0L) {
  fail(sprintf("No GMT pathways had >= %d genes present in expression matrix.", opts$min_set_size))
}

# Remove constant rows for Gaussian GSVA/zscore
rv <- apply(expr_log, 1L, stats::var, na.rm = TRUE)
expr_use <- expr_log[is.finite(rv) & rv > 1e-12, , drop = FALSE]
if (nrow(expr_use) < 5L) fail("Too few variable genes for GSVA scoring.")

method_used <- tolower(opts$method)
# GSVA 2.0 parameter object API
param <- switch(
  method_used,
  gsva = GSVA::gsvaParam(exprData = expr_use, geneSets = gene_sets, minSize = as.integer(opts$min_set_size), kcdf = "Gaussian"),
  ssgsea = GSVA::ssgseaParam(exprData = expr_use, geneSets = gene_sets, minSize = as.integer(opts$min_set_size)),
  zscore = GSVA::zscoreParam(exprData = expr_use, geneSets = gene_sets, minSize = as.integer(opts$min_set_size)),
  plage = GSVA::plageParam(exprData = expr_use, geneSets = gene_sets, minSize = as.integer(opts$min_set_size)),
  fail(sprintf("Unsupported --method '%s' (choose gsva, ssgsea, zscore, or plage).", opts$method))
)

scores_mat <- suppressMessages(suppressWarnings(GSVA::gsva(param, verbose = FALSE)))
if (is.null(scores_mat) || nrow(scores_mat) == 0L) fail("GSVA returned 0 scored pathways.")

# Optional group testing via limma moderated F / t test
group_tests <- data.frame()
ann_col <- NA
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  if (!is.null(opts$group_col) && opts$group_col %in% colnames(md)) {
    shared <- intersect(colnames(scores_mat), md[[scol]])
    if (length(shared) >= 4L) {
      md_al <- md[match(shared, md[[scol]]), , drop = FALSE]
      grp <- factor(trimws(as.character(md_al[[opts$group_col]])))
      ann_col <- data.frame(Group = as.character(grp), row.names = shared)
      if (nlevels(grp) >= 2L && all(table(grp) >= 2L)) {
        sc_sub <- scores_mat[, shared, drop = FALSE]
        mm <- stats::model.matrix(~ grp)
        fit <- limma::eBayes(limma::lmFit(sc_sub, mm))
        if (nlevels(grp) == 2L) {
          tt <- limma::topTable(fit, coef = 2L, number = Inf, sort.by = "P")
          group_tests <- data.frame(
            pathway = rownames(tt),
            diff_score = round(as.numeric(tt$logFC), 4L),
            stat = round(as.numeric(tt$t), 4L),
            p_value = as.numeric(tt$P.Value),
            q_value = as.numeric(tt$adj.P.Val),
            stringsAsFactors = FALSE
          )
        } else {
          tt <- limma::topTable(fit, coef = 2L:ncol(mm), number = Inf, sort.by = "F")
          group_tests <- data.frame(
            pathway = rownames(tt),
            diff_score = NA_real_,
            stat = round(as.numeric(tt$F), 4L),
            p_value = as.numeric(tt$P.Value),
            q_value = as.numeric(tt$adj.P.Val),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
scores_df <- cbind(data.frame(pathway = rownames(scores_mat), stringsAsFactors = FALSE), as.data.frame(round(scores_mat, 4L), check.names = FALSE))
scores_tsv <- file.path(outdir, "pathway-scores.tsv")
write_tsv_utf8(scores_df, scores_tsv)

tests_tsv <- NULL
if (nrow(group_tests) > 0L) {
  tests_tsv <- file.path(outdir, "pathway-group-tests.tsv")
  write_tsv_utf8(group_tests, tests_tsv)
}

# Heatmap of top pathways (up to 30 by variance or limma p-value)
hm_png <- file.path(outdir, "pathway-heatmap.png")
show_pws <- if (nrow(group_tests) > 0L) {
  utils::head(group_tests$pathway, 30L)
} else {
  pvars <- apply(scores_mat, 1L, stats::var, na.rm = TRUE)
  rownames(scores_mat)[order(pvars, decreasing = TRUE)][seq_len(min(30L, nrow(scores_mat)))]
}
hm_mat <- scores_mat[show_pws, , drop = FALSE]
if (!is.na(ann_col)[1L] && is.data.frame(ann_col)) {
  keep_cols <- intersect(colnames(hm_mat), rownames(ann_col))
  if (length(keep_cols) >= 2L) {
    hm_mat <- hm_mat[, keep_cols, drop = FALSE]
    ann_col <- ann_col[keep_cols, , drop = FALSE]
  } else {
    ann_col <- NA
  }
}
row_sds <- apply(hm_mat, 1L, stats::sd, na.rm = TRUE)
use_row_scale <- (ncol(hm_mat) >= 3L) && all(is.finite(row_sds) & row_sds > 1e-12)
rownames(hm_mat) <- substr(rownames(hm_mat), 1L, 45L)
open_png_device(hm_png, width = 8.2, height = max(4.5, 0.22 * nrow(hm_mat) + 2.0))
pheatmap::pheatmap(
  hm_mat,
  annotation_col = ann_col,
  cluster_rows = nrow(hm_mat) >= 2L && use_row_scale,
  cluster_cols = ncol(hm_mat) >= 2L,
  scale = if (use_row_scale) "row" else "none",
  color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9L, "RdBu")))(100L),
  main = sprintf("Pathway Activity (%s via GSVA)", toupper(method_used))
)
invisible(grDevices::dev.off())

inputs_used <- c(opts$input, opts$gmt, opts$metadata %||% "")
params_used <- list(method = method_used, min_set_size = opts$min_set_size, engine = "GSVA::gsva")
artifacts <- list(
  write_artifact(scores_tsv, "rna_pathway_score", "Single-sample GSVA pathway scores", inputs = inputs_used, parameters = params_used, shape = dim(scores_df)),
  write_artifact(hm_png, "rna_pathway_score", "Pathway activity heatmap", inputs = inputs_used, parameters = params_used)
)
if (!is.null(tests_tsv)) {
  artifacts[[length(artifacts) + 1L]] <- write_artifact(tests_tsv, "rna_pathway_score", "limma pathway group differential tests", inputs = inputs_used, parameters = params_used, shape = dim(group_tests))
}

emit(list(
  tool = "rna_pathway_score",
  engine = paste0("GSVA::gsva(", method_used, ") + limma"),
  n_samples = as.integer(ncol(scores_mat)),
  n_pathways_scored = as.integer(nrow(scores_mat)),
  top_group_tests = if (nrow(group_tests) > 0L) utils::head(group_tests, 10L) else list(),
  outputs = list(
    scores_table = scores_tsv,
    group_tests_table = tests_tsv,
    heatmap_figure = hm_png
  ),
  artifacts = artifacts
))
