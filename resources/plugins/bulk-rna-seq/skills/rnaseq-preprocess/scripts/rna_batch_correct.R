#!/usr/bin/env Rscript
# rna_batch_correct: Batch correction via Bioconductor sva::ComBat (Empirical Bayes),
# sva::ComBat_seq (negative binomial for raw counts), or limma::removeBatchEffect,
# with protected biological covariates and PC1-5 batch vs group variance diagnostics.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(sva)
  library(limma)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Expression matrix TSV/CSV."),
    list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE, help = "Sample metadata TSV/CSV."),
    list(flag = "--batch_col", dest = "batch_col", type = "character", required = TRUE, help = "Batch column name."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = NULL, help = "Protected condition column."),
    list(flag = "--covariates", dest = "covariates", type = "character", default = NULL, help = "Comma-separated protected covariates."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column."),
    list(flag = "--input_scale", dest = "input_scale", type = "character", default = "auto", help = "auto | counts | log"),
    list(flag = "--method", dest = "method", type = "character", default = "combat", help = "combat | combat_seq | limma"),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Batch effect removal via sva::ComBat / sva::ComBat_seq / limma::removeBatchEffect."
)

mat <- read_expression_matrix(opts$input)
md_info <- read_metadata_table(opts$metadata, opts$sample_col)
md <- md_info$df
scol <- md_info$sample_col

shared <- intersect(colnames(mat), md[[scol]])
if (length(shared) < 4L) fail(sprintf("Need >= 4 shared samples between matrix and metadata; found %d.", length(shared)))
mat <- mat[, shared, drop = FALSE]
md <- md[match(shared, md[[scol]]), , drop = FALSE]

if (!(opts$batch_col %in% colnames(md))) fail(sprintf("batch_col '%s' not in metadata.", opts$batch_col))
batch_vec <- trimws(as.character(md[[opts$batch_col]]))
if (any(is.na(batch_vec) | !nzchar(batch_vec))) fail("batch_col contains missing or blank values.")
batch_fac <- factor(batch_vec)
if (nlevels(batch_fac) < 2L) fail("batch_col must have at least 2 distinct batches.")
method_used <- tolower(opts$method)
if (identical(method_used, "auto")) method_used <- "combat"
if (!(method_used %in% c("combat", "combat_seq", "limma"))) {
  fail(sprintf("Unsupported --method '%s' (choose combat, combat_seq, or limma).", opts$method))
}
if (method_used %in% c("combat", "combat_seq") && any(table(batch_fac) < 2L)) {
  fail("Every batch must have at least 2 samples for ComBat/ComBat_seq (use --method limma or drop singleton batches).")
}

# Build protected biological model matrix
covs <- split_csv_arg(opts$covariates)
prot_cols <- unique(c(if (!is.null(opts$group_col) && nzchar(opts$group_col)) opts$group_col else character(0), covs))
for (cc in prot_cols) {
  if (!(cc %in% colnames(md))) fail(sprintf("Protected column '%s' not found in metadata.", cc))
  if (any(is.na(md[[cc]]) | !nzchar(trimws(as.character(md[[cc]]))))) {
    fail(sprintf("Protected column '%s' contains missing values.", cc))
  }
}

if (length(prot_cols) > 0L) {
  prot_df <- as.data.frame(lapply(prot_cols, function(cc) {
    v <- md[[cc]]
    num <- suppressWarnings(as.numeric(v))
    if (!identical(cc, opts$group_col) && all(is.finite(num)) && length(unique(num)) > 2L) num else factor(trimws(as.character(v)))
  }), stringsAsFactors = FALSE)
  colnames(prot_df) <- prot_cols
  mod <- stats::model.matrix(stats::as.formula(paste("~", paste(sprintf("`%s`", prot_cols), collapse = " + "))), data = prot_df)
  # Check collinearity between batch and protected design
  full_df <- cbind(data.frame(.batch = batch_fac), prot_df)
  mm_full <- stats::model.matrix(stats::as.formula(paste("~ .batch +", paste(sprintf("`%s`", prot_cols), collapse = " + "))), data = full_df)
  if (qr(mm_full)$rank < ncol(mm_full)) {
    fail("Batch and protected group/covariates are collinear/confounded; cannot separate batch from biology.")
  }
} else {
  mod <- stats::model.matrix(~ 1, data = data.frame(row.names = shared))
}

inferred_kind <- if (identical(opts$input_scale, "counts")) {
  "raw_counts"
} else if (identical(opts$input_scale, "log")) {
  "log_normalized"
} else {
  infer_value_kind(mat)
}

# Compute PCA variance explained by batch vs group (weighted across PC1..PC5)
compute_pca_metrics <- function(expr_mat, batch_f, group_v) {
  rv <- apply(expr_mat, 1L, stats::var, na.rm = TRUE)
  keep <- is.finite(rv) & rv > 1e-12
  if (sum(keep) < 2L) return(list(batch_r2_weighted = 0, group_r2_weighted = NA_real_, pca_df = NULL, var_exp = c(0, 0)))
  pca <- stats::prcomp(t(expr_mat[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  ve <- (pca$sdev^2) / sum(pca$sdev^2)
  k <- min(5L, ncol(pca$x))
  ve_k <- ve[seq_len(k)]
  r2_one <- function(pc, grp) {
    if (is.null(grp) || length(unique(grp)) < 2L) return(NA_real_)
    fit <- stats::lm(pc ~ factor(grp))
    summary(fit)$r.squared
  }
  b_r2 <- vapply(seq_len(k), function(j) r2_one(pca$x[, j], batch_f), numeric(1L))
  b_weighted <- sum(b_r2 * ve_k, na.rm = TRUE) / max(sum(ve_k), 1e-12)
  g_weighted <- if (!is.null(group_v) && length(unique(group_v)) >= 2L) {
    g_r2 <- vapply(seq_len(k), function(j) r2_one(pca$x[, j], group_v), numeric(1L))
    sum(g_r2 * ve_k, na.rm = TRUE) / max(sum(ve_k), 1e-12)
  } else {
    NA_real_
  }
  pca_df <- data.frame(
    sample = colnames(expr_mat),
    PC1 = pca$x[, 1L],
    PC2 = if (ncol(pca$x) >= 2L) pca$x[, 2L] else 0,
    batch = as.character(batch_f),
    group = if (!is.null(group_v)) as.character(group_v) else "All",
    stringsAsFactors = FALSE
  )
  list(
    batch_r2_weighted = round(b_weighted, 4L),
    group_r2_weighted = if (is.na(g_weighted)) NULL else round(g_weighted, 4L),
    pc1_var_pct = round(ve[[1L]] * 100, 2L),
    pc2_var_pct = round(if (length(ve) >= 2L) ve[[2L]] * 100 else 0, 2L),
    pca_df = pca_df
  )
}

group_vec <- if (!is.null(opts$group_col) && nzchar(opts$group_col)) trimws(as.character(md[[opts$group_col]])) else NULL

if (identical(method_used, "combat_seq")) {
  if (!identical(inferred_kind, "raw_counts")) {
    fail("--method combat_seq requires raw integer counts.")
  }
  covar_mod <- if (ncol(mod) > 1L) mod[, -1L, drop = FALSE] else NULL
  adj_counts <- suppressMessages(sva::ComBat_seq(
    counts = round(mat),
    batch = batch_fac,
    covar_mod = covar_mod
  ))
  log_before <- to_log2_cpm(mat, "raw_counts")
  log_after <- to_log2_cpm(adj_counts, "raw_counts")
  out_mat <- adj_counts
  method_label <- "sva::ComBat_seq"
} else {
  log_before <- to_log2_cpm(mat, inferred_kind)
  # Filter genes with zero variance within ANY batch (ComBat requires non-zero within-batch variance)
  batch_levels <- levels(batch_fac)
  keep_genes <- apply(log_before, 1L, function(x) {
    if (!all(is.finite(x)) || stats::sd(x) <= 1e-10) return(FALSE)
    if (identical(method_used, "limma")) return(TRUE)
    all(vapply(batch_levels, function(b) stats::sd(x[batch_fac == b]) > 1e-10, logical(1L)))
  })
  if (sum(keep_genes) < 2L) fail("Fewer than 2 non-constant genes for batch correction.")
  Y_sub <- log_before[keep_genes, , drop = FALSE]
  if (identical(method_used, "limma")) {
    adj_sub <- limma::removeBatchEffect(Y_sub, batch = batch_fac, design = mod)
    method_label <- "limma::removeBatchEffect"
  } else {
    adj_sub <- suppressMessages(sva::ComBat(
      dat = Y_sub,
      batch = batch_fac,
      mod = mod,
      par.prior = TRUE,
      prior.plots = FALSE
    ))
    method_label <- "sva::ComBat"
  }
  log_after <- log_before
  log_after[keep_genes, ] <- adj_sub
  out_mat <- log_after
}

m_before <- compute_pca_metrics(log_before, batch_fac, group_vec)
m_after <- compute_pca_metrics(log_after, batch_fac, group_vec)

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

out_df <- cbind(data.frame(gene = rownames(out_mat), stringsAsFactors = FALSE), as.data.frame(round(out_mat, 6L), check.names = FALSE))
out_fname <- if (identical(method_used, "combat_seq")) "batch_corrected_counts.tsv" else "batch_corrected_log_expr.tsv"
out_tsv <- file.path(outdir, out_fname)
write_tsv_utf8(out_df, out_tsv)

# Before / After PCA plot
pca_png <- file.path(outdir, "batch-correction-pca.png")
batch_cols <- phi_palette(length(unique(m_before$pca_df$batch)), "Prism")
n_grp_shp <- length(unique(m_before$pca_df$group))
grp_shp_vals <- rep(c(16L, 17L, 15L, 18L, 3L, 4L, 8L, 1L, 2L, 0L), length.out = n_grp_shp)
p1 <- ggplot2::ggplot(m_before$pca_df, ggplot2::aes(x = PC1, y = PC2, colour = batch, shape = group)) +
  ggplot2::geom_point(size = 3.5, alpha = 0.9) +
  ggplot2::scale_colour_manual(values = batch_cols) +
  ggplot2::scale_shape_manual(values = grp_shp_vals) +
  ggplot2::labs(
    title = sprintf("Before (%s)", method_label),
    subtitle = sprintf("Batch R2 = %.3f", m_before$batch_r2_weighted),
    x = sprintf("PC1 (%.1f%%)", m_before$pc1_var_pct),
    y = sprintf("PC2 (%.1f%%)", m_before$pc2_var_pct)
  ) + theme_phi()

p2 <- ggplot2::ggplot(m_after$pca_df, ggplot2::aes(x = PC1, y = PC2, colour = batch, shape = group)) +
  ggplot2::geom_point(size = 3.5, alpha = 0.9) +
  ggplot2::scale_colour_manual(values = batch_cols) +
  ggplot2::scale_shape_manual(values = grp_shp_vals) +
  ggplot2::labs(
    title = sprintf("After (%s)", method_label),
    subtitle = sprintf("Batch R2 = %.3f", m_after$batch_r2_weighted),
    x = sprintf("PC1 (%.1f%%)", m_after$pc1_var_pct),
    y = sprintf("PC2 (%.1f%%)", m_after$pc2_var_pct)
  ) + theme_phi()

p_comb <- p1 + p2 + patchwork::plot_layout(guides = "collect")
save_ggplot(p_comb, pca_png, width = 10.5, height = 4.8)

inputs_used <- c(opts$input, opts$metadata)
params_used <- list(batch_col = opts$batch_col, group_col = opts$group_col, covariates = covs, method = method_label)
artifacts <- list(
  write_artifact(out_tsv, "rna_batch_correct", "Batch-corrected expression matrix", inputs = inputs_used, parameters = params_used, shape = dim(out_df)),
  write_artifact(pca_png, "rna_batch_correct", "Before vs after batch-correction PCA", inputs = inputs_used, parameters = params_used)
)

emit(list(
  tool = "rna_batch_correct",
  method = method_label,
  inferred_input_kind = inferred_kind,
  n_genes = as.integer(nrow(out_mat)),
  n_samples = as.integer(ncol(out_mat)),
  batches = as.list(levels(batch_fac)),
  protected_design_columns = as.list(colnames(mod)),
  metrics_before = list(batch_r2_weighted = m_before$batch_r2_weighted, group_r2_weighted = m_before$group_r2_weighted),
  metrics_after = list(batch_r2_weighted = m_after$batch_r2_weighted, group_r2_weighted = m_after$group_r2_weighted),
  warning_count_model = "Batch-corrected log-scale profiles are for PCA/WGCNA/GSVA/TME only; pass ~ batch + condition to DESeq2/edgeR instead.",
  outputs = list(
    corrected_matrix = out_tsv,
    pca_figure = pca_png
  ),
  artifacts = artifacts
))
