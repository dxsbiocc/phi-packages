#!/usr/bin/env Rscript
# rna_de: Core bulk RNA-seq & microarray differential expression:
#   - Raw counts       -> DESeq2 (+ ashr/apeglm shrinkage), edgeR (TMM + QLF), or limma-voom
#   - FPKM / TPM       -> limma-trend (log2(x+1) if linear + limma::eBayes(trend=TRUE, robust=TRUE))
#   - Microarray / log -> limma (GEO2R auto-log2 + optional quantile normalization + eBayes(robust=TRUE))
# Strictly blocks running count models (DESeq2/edgeR/voom) on FPKM/TPM/microarray inputs.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--counts", dest = "counts", type = "character", default = NULL, help = "Expression/count matrix TSV/CSV (alias of --input)."),
    list(flag = "--input", dest = "input", type = "character", default = NULL, help = "Expression/count matrix TSV/CSV (counts, FPKM, TPM, or microarray)."),
    list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE, help = "Sample metadata TSV/CSV."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column in metadata."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Primary condition column."),
    list(flag = "--case", dest = "case", type = "character", required = TRUE, help = "Case / treated group level."),
    list(flag = "--control", dest = "control", type = "character", required = TRUE, help = "Control / reference group level."),
    list(flag = "--covariates", dest = "covariates", type = "character", default = NULL, help = "Optional comma-separated covariates (e.g. batch,sex)."),
    list(flag = "--input_type", dest = "input_type", type = "character", default = "auto", help = "auto | counts | tpm | fpkm | cpm | log_expr | microarray"),
    list(flag = "--method", dest = "method", type = "character", default = "auto", help = "auto | deseq2 | edger | limma_voom | limma_trend | limma"),
    list(flag = "--normalize", dest = "normalize", type = "character", default = "none", help = "Between-array normalization for microarray/continuous: none | quantile"),
    list(flag = "--lfc_shrink", dest = "lfc_shrink", type = "character", default = "ashr", help = "DESeq2 LFC shrinkage: ashr | apeglm | normal | none"),
    list(flag = "--min_count", dest = "min_count", type = "integer", default = 10L, help = "Minimum total count across samples (counts mode only)."),
    list(flag = "--padj", dest = "padj", type = "double", default = 0.05, help = "Adjusted p-value significance threshold."),
    list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0, help = "|log2FC| significance threshold."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Differential expression via DESeq2 / edgeR / limma-voom (counts) or limma-trend / limma (FPKM/TPM/microarray)."
)

input_path <- opts$input %||% opts$counts
if (is.null(input_path) || !nzchar(input_path)) fail("Provide --input (or --counts) expression/count matrix.")

mat <- read_expression_matrix(input_path)
md_info <- read_metadata_table(opts$metadata, opts$sample_col)
md <- md_info$df
scol <- md_info$sample_col

if (!(opts$group_col %in% colnames(md))) fail(sprintf("group_col '%s' not found in metadata.", opts$group_col))
shared <- intersect(colnames(mat), md[[scol]])
if (length(shared) < 4L) fail(sprintf("Need >= 4 shared samples; found %d.", length(shared)))

mat <- mat[, shared, drop = FALSE]
md <- md[match(shared, md[[scol]]), , drop = FALSE]
md[[opts$group_col]] <- trimws(as.character(md[[opts$group_col]]))

keep_samp <- md[[opts$group_col]] %in% c(opts$case, opts$control)
if (sum(keep_samp) < 4L) fail("Fewer than 4 samples belong to --case and --control.")
mat <- mat[, keep_samp, drop = FALSE]
md <- md[keep_samp, , drop = FALSE]

n_case <- sum(md[[opts$group_col]] == opts$case)
n_ctrl <- sum(md[[opts$group_col]] == opts$control)
if (n_case < 2L || n_ctrl < 2L) fail(sprintf("Need >= 2 replicates per group (got case=%d, control=%d).", n_case, n_ctrl))

# Infer input_type & check linear vs log2 scale (GEO2R quantile heuristic)
warnings_list <- character(0)
inferred_kind <- infer_value_kind(mat)
input_type <- tolower(opts$input_type)
if (identical(input_type, "auto")) {
  if (identical(inferred_kind, "raw_counts")) {
    # Guard against rounded TPM (colSums ~ 1e6)
    med_cs <- stats::median(colSums(mat, na.rm = TRUE))
    if (abs(med_cs - 1e6) < 1e3 && all(abs(colSums(mat, na.rm = TRUE) - 1e6) < 1e3)) {
      input_type <- "tpm"
      warnings_list <- c(warnings_list, "All sample column sums equal ~1,000,000; treating matrix as TPM rather than raw counts.")
    } else {
      input_type <- "counts"
    }
  } else if (identical(inferred_kind, "linear_normalized")) {
    input_type <- "tpm"
  } else {
    input_type <- "log_expr"
  }
}

# Resolve method and enforce count-model guard
method_used <- tolower(opts$method)
count_methods <- c("deseq2", "edger", "limma_voom")
if (identical(method_used, "auto")) {
  method_used <- if (identical(input_type, "counts")) {
    "deseq2"
  } else if (input_type %in% c("tpm", "fpkm", "cpm")) {
    "limma_trend"
  } else {
    "limma"
  }
}
if (method_used %in% count_methods && !identical(input_type, "counts")) {
  fail(sprintf(
    "Cannot run count-based method '%s' on %s data (violates negative-binomial count model). Use --method limma_trend (for FPKM/TPM) or --method limma (for microarray/log expression).",
    method_used, input_type
  ))
}
if (method_used %in% count_methods && !identical(inferred_kind, "raw_counts")) {
  fail(sprintf(
    "Method '%s' requires non-negative integer raw counts, but input appears to be '%s'. Use --method limma_trend or --method limma instead.",
    method_used, inferred_kind
  ))
}

# Build design formula
covs <- split_csv_arg(opts$covariates)
design_df <- data.frame(
  .condition = stats::relevel(factor(md[[opts$group_col]]), ref = opts$control),
  row.names = colnames(mat)
)
cov_terms <- character(0)
for (cc in covs) {
  if (!(cc %in% colnames(md))) fail(sprintf("Covariate '%s' not found in metadata.", cc))
  v <- md[[cc]]
  if (any(is.na(v) | !nzchar(trimws(as.character(v))))) fail(sprintf("Covariate '%s' has missing values.", cc))
  num <- suppressWarnings(as.numeric(v))
  if (all(is.finite(num)) && length(unique(num)) > 2L) {
    design_df[[cc]] <- num
  } else {
    design_df[[cc]] <- factor(trimws(as.character(v)))
  }
  cov_terms <- c(cov_terms, sprintf("`%s`", cc))
}
form_str <- paste("~", paste(c(cov_terms, ".condition"), collapse = " + "))
design_formula <- stats::as.formula(form_str)
mm <- stats::model.matrix(design_formula, data = design_df)
if (qr(mm)$rank < ncol(mm)) fail("Design matrix is rank-deficient (collinear covariates/condition).")
cond_col_idx <- grep("^\\.condition", colnames(mm))[[1L]]

shrink_used <- "none"
log2_applied <- FALSE
norm_applied <- "none"

if (method_used %in% count_methods) {
  if (any(!is.finite(mat)) || any(mat < 0)) fail("Count matrix contains negative or non-finite values.")
  counts_int <- round(mat)
  keep_genes <- rowSums(counts_int) >= opts$min_count
  if (sum(keep_genes) < 10L) fail(sprintf("Only %d genes passed min_count >= %d.", sum(keep_genes), opts$min_count))
  counts_int <- counts_int[keep_genes, , drop = FALSE]

  if (identical(method_used, "deseq2")) {
    dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(
      countData = counts_int, colData = design_df, design = design_formula
    ))
    dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
    res_raw <- DESeq2::results(dds, contrast = c(".condition", opts$case, opts$control), alpha = opts$padj)
    res_use <- res_raw
    cond_coef <- grep("^\\.condition_", DESeq2::resultsNames(dds), value = TRUE)

    if (!identical(tolower(opts$lfc_shrink), "none")) {
      req_shrink <- tolower(opts$lfc_shrink)
      if (identical(req_shrink, "apeglm") && requireNamespace("apeglm", quietly = TRUE) && length(cond_coef) == 1L) {
        res_use <- suppressMessages(DESeq2::lfcShrink(dds, coef = cond_coef[[1L]], res = res_raw, type = "apeglm", quiet = TRUE))
        shrink_used <- "apeglm"
      } else if (identical(req_shrink, "normal")) {
        res_use <- suppressMessages(DESeq2::lfcShrink(dds, contrast = c(".condition", opts$case, opts$control), res = res_raw, type = "normal", quiet = TRUE))
        shrink_used <- "normal"
      } else if (requireNamespace("ashr", quietly = TRUE)) {
        res_use <- suppressMessages(DESeq2::lfcShrink(dds, contrast = c(".condition", opts$case, opts$control), res = res_raw, type = "ashr", quiet = TRUE))
        shrink_used <- "ashr"
      } else {
        warnings_list <- c(warnings_list, sprintf("Requested lfc_shrink='%s' unavailable; using unshrunken Wald LFC.", req_shrink))
      }
    }
    de_df <- data.frame(
      gene = rownames(res_raw),
      baseMean = as.numeric(res_raw$baseMean),
      log2fc = as.numeric(res_use$log2FoldChange),
      log2fc_raw = as.numeric(res_raw$log2FoldChange),
      lfcSE = as.numeric(res_use$lfcSE),
      stat = as.numeric(res_raw$stat),
      pvalue = as.numeric(res_raw$pvalue),
      padj = as.numeric(res_raw$padj),
      stringsAsFactors = FALSE
    )
    norm_counts <- DESeq2::counts(dds, normalized = TRUE)
    norm_applied <- "DESeq2_median_of_ratios"
  } else if (identical(method_used, "edger")) {
    dge <- edgeR::DGEList(counts = counts_int)
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    dge <- edgeR::estimateDisp(dge, mm)
    fit <- edgeR::glmQLFit(dge, mm)
    qlf <- edgeR::glmQLFTest(fit, coef = cond_col_idx)
    tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
    de_df <- data.frame(
      gene = rownames(tt),
      baseMean = 2^as.numeric(tt$logCPM),
      log2fc = as.numeric(tt$logFC),
      log2fc_raw = as.numeric(tt$logFC),
      lfcSE = NA_real_,
      stat = sign(as.numeric(tt$logFC)) * sqrt(pmax(as.numeric(tt$F), 0)),
      pvalue = as.numeric(tt$PValue),
      padj = as.numeric(tt$FDR),
      stringsAsFactors = FALSE
    )
    norm_counts <- edgeR::cpm(dge, normalized.lib.sizes = TRUE)
    norm_applied <- "edgeR_TMM_CPM"
  } else {
    dge <- edgeR::DGEList(counts = counts_int)
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    v <- limma::voom(dge, mm, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(v, mm), robust = TRUE)
    tt <- limma::topTable(fit, coef = cond_col_idx, number = Inf, sort.by = "none")
    de_df <- data.frame(
      gene = rownames(tt),
      baseMean = 2^as.numeric(tt$AveExpr),
      log2fc = as.numeric(tt$logFC),
      log2fc_raw = as.numeric(tt$logFC),
      lfcSE = NA_real_,
      stat = as.numeric(tt$t),
      pvalue = as.numeric(tt$P.Value),
      padj = as.numeric(tt$adj.P.Val),
      stringsAsFactors = FALSE
    )
    norm_counts <- 2^v$E
    norm_applied <- "edgeR_TMM_voom"
  }
} else if (method_used %in% c("limma_trend", "limma")) {
  # Continuous expression: FPKM / TPM / Microarray / log-normalized
  expr <- mat
  # GEO2R exact auto-log2 heuristic
  qx <- as.numeric(stats::quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
  needs_log2 <- (qx[5] > 100) || ((qx[6] - qx[1] > 50) && (qx[2] > 0)) || (input_type %in% c("tpm", "fpkm", "cpm") && qx[6] > 35)
  if (isTRUE(needs_log2)) {
    expr <- log2(pmax(expr, 0) + 1)
    log2_applied <- TRUE
  }
  # Optional quantile normalization for microarray
  if (identical(tolower(opts$normalize), "quantile")) {
    expr <- limma::normalizeBetweenArrays(expr, method = "quantile")
    norm_applied <- "quantile"
  }
  # Drop all-NA or zero-variance rows
  rv <- apply(expr, 1L, stats::var, na.rm = TRUE)
  keep_g <- is.finite(rv) & rv > 1e-12
  if (sum(keep_g) < 10L) fail("Fewer than 10 variable features available for limma.")
  expr <- expr[keep_g, , drop = FALSE]

  use_trend <- identical(method_used, "limma_trend")
  fit <- limma::lmFit(expr, mm)
  fit <- limma::eBayes(fit, trend = use_trend, robust = TRUE)
  tt <- limma::topTable(fit, coef = cond_col_idx, number = Inf, sort.by = "none")
  de_df <- data.frame(
    gene = rownames(tt),
    baseMean = as.numeric(tt$AveExpr),
    log2fc = as.numeric(tt$logFC),
    log2fc_raw = as.numeric(tt$logFC),
    lfcSE = NA_real_,
    stat = as.numeric(tt$t),
    pvalue = as.numeric(tt$P.Value),
    padj = as.numeric(tt$adj.P.Val),
    stringsAsFactors = FALSE
  )
  norm_counts <- expr
} else {
  fail(sprintf("Unsupported --method '%s' (choose auto, deseq2, edger, limma_voom, limma_trend, or limma).", opts$method))
}

de_df$significant <- !is.na(de_df$padj) & de_df$padj <= opts$padj & abs(de_df$log2fc) >= opts$log2fc
de_df$direction <- ifelse(!de_df$significant, "ns", ifelse(de_df$log2fc > 0, "up", "down"))
de_df <- de_df[order(ifelse(is.na(de_df$padj), 1, de_df$padj), ifelse(is.na(de_df$pvalue), 1, de_df$pvalue), -abs(de_df$log2fc)), , drop = FALSE]
rownames(de_df) <- NULL

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
de_tsv <- file.path(outdir, "de-results.tsv")
write_tsv_utf8(de_df, de_tsv)
sig_df <- de_df[de_df$significant, , drop = FALSE]
sig_tsv <- file.path(outdir, "de-significant.tsv")
write_tsv_utf8(sig_df, sig_tsv)

norm_df <- cbind(data.frame(gene = rownames(norm_counts), stringsAsFactors = FALSE), as.data.frame(round(norm_counts, 4L), check.names = FALSE))
norm_tsv <- file.path(outdir, "normalized-counts.tsv")
write_tsv_utf8(norm_df, norm_tsv)

# Volcano plot
volcano_png <- file.path(outdir, "volcano.png")
plot_df <- de_df[is.finite(de_df$log2fc) & is.finite(de_df$pvalue), , drop = FALSE]
plot_df$neg_log10_p <- -log10(pmax(plot_df$pvalue, 1e-300))
top_lbl <- utils::head(plot_df[plot_df$significant, , drop = FALSE], 15L)

p_vol <- ggplot2::ggplot(plot_df, ggplot2::aes(x = log2fc, y = neg_log10_p, color = direction)) +
  ggplot2::geom_point(alpha = 0.7, size = 1.6) +
  ggplot2::scale_color_manual(values = PHI_DE_COLORS) +
  ggplot2::geom_vline(xintercept = c(-opts$log2fc, opts$log2fc), linetype = "dashed", color = "#475569") +
  ggrepel::geom_text_repel(data = top_lbl, ggplot2::aes(label = gene), size = 2.8, max.overlaps = 15, show.legend = FALSE) +
  ggplot2::labs(
    title = sprintf("Differential Expression (%s [%s]: %s vs %s)", toupper(method_used), input_type, opts$case, opts$control),
    x = "log2 Fold Change",
    y = "-log10(p-value)",
    color = "Direction"
  ) + theme_phi()
save_ggplot(p_vol, volcano_png, width = 7.4, height = 5.4)

# MA plot
ma_png <- file.path(outdir, "ma-plot.png")
plot_df$x_ma <- if (method_used %in% count_methods) log10(pmax(plot_df$baseMean, 0) + 1) else plot_df$baseMean
p_ma <- ggplot2::ggplot(plot_df, ggplot2::aes(x = x_ma, y = log2fc, color = direction)) +
  ggplot2::geom_point(alpha = 0.65, size = 1.5) +
  ggplot2::scale_color_manual(values = PHI_DE_COLORS) +
  ggplot2::geom_hline(yintercept = 0, color = "#334155") +
  ggplot2::labs(
    title = sprintf("MA Plot (%s: %s vs %s)", toupper(method_used), opts$case, opts$control),
    x = if (method_used %in% count_methods) "log10(Mean Expression + 1)" else "Average log2 Expression",
    y = "log2 Fold Change",
    color = "Direction"
  ) + theme_phi()
save_ggplot(p_ma, ma_png, width = 7.2, height = 5.0)

inputs_used <- c(input_path, opts$metadata)
params_used <- list(
  input_type = input_type, method = method_used, lfc_shrink = shrink_used,
  log2_applied = log2_applied, normalize = norm_applied,
  design = form_str, case = opts$case, control = opts$control, padj = opts$padj, log2fc = opts$log2fc
)
artifacts <- list(
  write_artifact(de_tsv, "rna_de", "Differential expression results table", inputs = inputs_used, parameters = params_used, shape = dim(de_df)),
  write_artifact(sig_tsv, "rna_de", "Significant differentially expressed genes", inputs = inputs_used, parameters = params_used, shape = dim(sig_df)),
  write_artifact(norm_tsv, "rna_de", "Normalized expression matrix", inputs = inputs_used, parameters = params_used, shape = dim(norm_df)),
  write_artifact(volcano_png, "rna_de", "Volcano plot", inputs = inputs_used, parameters = params_used),
  write_artifact(ma_png, "rna_de", "MA plot", inputs = inputs_used, parameters = params_used)
)

n_up <- sum(de_df$direction == "up")
n_down <- sum(de_df$direction == "down")
emit(list(
  tool = "rna_de",
  input_type = input_type,
  method = method_used,
  lfc_shrink = shrink_used,
  log2_applied = isTRUE(log2_applied),
  normalize = norm_applied,
  design = form_str,
  case = opts$case,
  control = opts$control,
  n_case = as.integer(n_case),
  n_control = as.integer(n_ctrl),
  n_genes_tested = as.integer(nrow(de_df)),
  n_significant = as.integer(n_up + n_down),
  n_up = as.integer(n_up),
  n_down = as.integer(n_down),
  top_genes = utils::head(de_df, 20L),
  outputs = list(
    de_table = de_tsv,
    de_significant = sig_tsv,
    normalized_counts = norm_tsv,
    volcano_figure = volcano_png,
    ma_figure = ma_png
  ),
  warnings = as.list(warnings_list),
  artifacts = artifacts
))
