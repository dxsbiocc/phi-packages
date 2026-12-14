#!/usr/bin/env Rscript
# rna_qc: Bulk RNA-seq exploratory QC (aligned with Cambridge Bulk RNA-seq 07_Data_Exploration
# & visualization plugin ggprism + Qualitative.Prism styling):
#   - DESeq2::vst() / edgeR TMM log2-CPM normalization
#   - Two-factor PCA (color = --group_col, shape = --shape_col) + PC variance scree plot
#   - Library size barplot + normalized expression distribution boxplot
#   - Sample-to-sample Pearson correlation heatmap (pheatmap) with multi-factor annotations

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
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
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Optional sample metadata TSV/CSV."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Primary factor column for PCA color."),
    list(flag = "--shape_col", dest = "shape_col", type = "character", default = NULL, help = "Optional secondary factor column for two-factor PCA shape (e.g. batch, timepoint)."),
    list(flag = "--top_var", dest = "top_var", type = "integer", default = 500L, help = "Top variable genes for PCA."),
    list(flag = "--min_corr_outlier", dest = "min_corr_outlier", type = "double", default = 0.80, help = "Median Pearson correlation cutoff for outlier flagging."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Bulk RNA-seq sample QC: DESeq2 VST/edgeR TMM, two-factor PCA + scree plot, distribution boxplots, and correlation heatmap."
)

mat <- read_expression_matrix(opts$input)
if (ncol(mat) < 2L) fail("rna_qc requires at least 2 samples.")
if (nrow(mat) < 5L) fail("rna_qc requires at least 5 genes.")

value_kind <- infer_value_kind(mat)
lib_sizes <- colSums(pmax(mat, 0), na.rm = TRUE)
detected_genes <- colSums(mat > 0, na.rm = TRUE)

# Normalize via DESeq2::vst when raw counts with >= 1000 genes and >= 4 samples, else edgeR TMM log2-CPM
transform_used <- "log_as_is"
if (identical(value_kind, "raw_counts")) {
  if (requireNamespace("DESeq2", quietly = TRUE) && nrow(mat) >= 1000L && ncol(mat) >= 4L) {
    norm_mat <- tryCatch({
      transform_used <- "DESeq2_vst"
      DESeq2::vst(round(mat), blind = TRUE)
    }, error = function(e) {
      transform_used <<- "edgeR_TMM_log2CPM"
      to_log2_cpm(mat, "raw_counts")
    })
  } else {
    transform_used <- "edgeR_TMM_log2CPM"
    norm_mat <- to_log2_cpm(mat, "raw_counts")
  }
} else if (identical(value_kind, "linear_normalized")) {
  transform_used <- "log2_plus_1"
  norm_mat <- log2(pmax(mat, 0) + 1)
} else {
  norm_mat <- mat
  norm_mat[!is.finite(norm_mat)] <- 0
}

# Metadata alignment (primary group_col + optional secondary shape_col for two-factor PCA)
groups <- rep("All", ncol(norm_mat))
names(groups) <- colnames(norm_mat)
shapes <- NULL
has_group <- FALSE
has_shape <- FALSE
shape_col_used <- opts$shape_col

if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  m_idx <- match(colnames(norm_mat), md[[scol]])
  matched <- !is.na(m_idx)

  if (!is.null(opts$group_col) && opts$group_col %in% colnames(md) && any(matched)) {
    groups[matched] <- trimws(as.character(md[[opts$group_col]][m_idx[matched]]))
    groups[!matched] <- "Unmatched"
    has_group <- TRUE
  }
  if (!is.null(shape_col_used) && nzchar(shape_col_used)) {
    if (!(shape_col_used %in% colnames(md))) {
      fail(sprintf("shape_col '%s' not found in metadata columns: %s", shape_col_used, paste(colnames(md), collapse = ", ")))
    }
    if (any(matched)) {
      shapes <- rep("Unmatched", ncol(norm_mat))
      names(shapes) <- colnames(norm_mat)
      shapes[matched] <- trimws(as.character(md[[shape_col_used]][m_idx[matched]]))
      has_shape <- TRUE
    }
  }
}

# PCA on top variable genes
gene_vars <- apply(norm_mat, 1L, stats::var, na.rm = TRUE)
gene_vars[!is.finite(gene_vars)] <- 0
keep_idx <- which(gene_vars > 1e-12)
if (length(keep_idx) < 2L) fail("Fewer than 2 variable genes available for PCA.")
ord <- keep_idx[order(gene_vars[keep_idx], decreasing = TRUE)]
n_top <- min(as.integer(opts$top_var), length(ord))
pca_mat <- t(norm_mat[ord[seq_len(n_top)], , drop = FALSE])
pca_fit <- stats::prcomp(pca_mat, center = TRUE, scale. = FALSE)
var_exp <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2)
n_pcs <- min(5L, ncol(pca_fit$x))
pca_var_list <- round(var_exp[seq_len(n_pcs)] * 100, 2L)

# Sample-sample Pearson correlation on expressed variable genes
corr_mat <- stats::cor(norm_mat[keep_idx, , drop = FALSE], method = "pearson", use = "pairwise.complete.obs")
diag(corr_mat) <- NA_real_
med_corr <- apply(corr_mat, 1L, stats::median, na.rm = TRUE)
diag(corr_mat) <- 1.0
flagged <- names(med_corr)[is.finite(med_corr) & med_corr < opts$min_corr_outlier]

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 1. Sample QC table
qc_df <- data.frame(
  sample = colnames(norm_mat),
  group = unname(groups),
  library_size = as.numeric(lib_sizes),
  detected_genes = as.integer(detected_genes),
  median_pearson_r = round(as.numeric(med_corr), 4L),
  flagged_outlier = colnames(norm_mat) %in% flagged,
  PC1 = round(pca_fit$x[, 1L], 4L),
  PC2 = if (ncol(pca_fit$x) >= 2L) round(pca_fit$x[, 2L], 4L) else 0,
  stringsAsFactors = FALSE
)
if (has_shape) qc_df$shape_factor <- unname(shapes)
qc_tsv <- file.path(outdir, "sample-qc.tsv")
write_tsv_utf8(qc_df, qc_tsv)

# 2. Two-factor PCA + Scree Plot (visualization plugin ggprism + Qualitative.Prism style)
pca_png <- file.path(outdir, "pca.png")
n_grp <- length(unique(qc_df$group))
grp_cols <- phi_palette(n_grp, "Prism")

if (has_shape) {
  n_shp <- length(unique(qc_df$shape_factor))
  shp_vals <- rep(c(16L, 17L, 15L, 18L, 3L, 4L, 8L, 1L, 2L, 0L, 5L, 6L), length.out = n_shp)
  p_pca <- ggplot2::ggplot(qc_df, ggplot2::aes(x = PC1, y = PC2, colour = group, shape = shape_factor, label = sample)) +
    ggplot2::geom_point(size = 3.8, alpha = 0.92, stroke = 0.6) +
    ggrepel::geom_text_repel(size = 2.9, colour = "#0F172A", max.overlaps = 20, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = grp_cols) +
    ggplot2::scale_shape_manual(values = shp_vals) +
    ggplot2::labs(
      title = sprintf("Two-Factor PCA (%s)", transform_used),
      subtitle = sprintf("Top %d variable genes | Color: %s | Shape: %s", n_top, opts$group_col, shape_col_used),
      x = sprintf("PC1 (%.1f%%)", pca_var_list[[1L]]),
      y = sprintf("PC2 (%.1f%%)", if (length(pca_var_list) >= 2L) pca_var_list[[2L]] else 0),
      colour = opts$group_col,
      shape = shape_col_used
    ) +
    theme_phi()
} else {
  p_pca <- ggplot2::ggplot(qc_df, ggplot2::aes(x = PC1, y = PC2, colour = group, label = sample)) +
    ggplot2::geom_point(size = 3.8, alpha = 0.92, stroke = 0.6) +
    ggrepel::geom_text_repel(size = 2.9, colour = "#0F172A", max.overlaps = 20, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = grp_cols) +
    ggplot2::labs(
      title = sprintf("Bulk RNA-seq PCA (%s)", transform_used),
      subtitle = sprintf("Top %d variable genes", n_top),
      x = sprintf("PC1 (%.1f%%)", pca_var_list[[1L]]),
      y = sprintf("PC2 (%.1f%%)", if (length(pca_var_list) >= 2L) pca_var_list[[2L]] else 0),
      colour = if (has_group) opts$group_col else "Group"
    ) +
    theme_phi()
}

n_scree <- min(10L, length(var_exp))
scree_df <- data.frame(
  PC = factor(paste0("PC", seq_len(n_scree)), levels = paste0("PC", seq_len(n_scree))),
  var_pct = round(var_exp[seq_len(n_scree)] * 100, 2L)
)
p_scree <- ggplot2::ggplot(scree_df, ggplot2::aes(x = PC, y = var_pct)) +
  ggplot2::geom_col(fill = "#1d6996", alpha = 0.88, width = 0.65) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", var_pct)), vjust = -0.35, size = 2.7) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
  ggplot2::labs(title = "PCA Variance Explained", x = NULL, y = "% Variance") +
  theme_phi(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

p_pca_full <- p_pca + p_scree + patchwork::plot_layout(widths = c(1.65, 1.0))
save_ggplot(p_pca_full, pca_png, width = 11.2, height = 5.4)

# 3. Sample QC overview: Library Size barplot + Normalized expression distribution boxplot
qc_overview_png <- file.path(outdir, "sample-qc-overview.png")
qc_df$sample_f <- factor(qc_df$sample, levels = qc_df$sample)
p_lib <- ggplot2::ggplot(qc_df, ggplot2::aes(x = sample_f, y = library_size / 1e6, fill = group)) +
  ggplot2::geom_col(alpha = 0.9, width = 0.72) +
  ggplot2::scale_fill_manual(values = grp_cols) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
  ggplot2::labs(
    title = "Library Size per Sample",
    x = NULL, y = "Total Counts / Signal (Millions)",
    fill = if (has_group) opts$group_col else "Group"
  ) +
  theme_phi(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

# Subsample up to 2000 genes for fast crisp boxplot rendering
box_idx <- if (nrow(norm_mat) > 2000L) seq.int(1L, nrow(norm_mat), length.out = 2000L) else seq_len(nrow(norm_mat))
box_dt <- data.table::melt(
  data.table::as.data.table(norm_mat[as.integer(box_idx), , drop = FALSE]),
  measure.vars = colnames(norm_mat),
  variable.name = "sample",
  value.name = "expr"
)
box_dt[, group := groups[as.character(sample)]]
p_box <- ggplot2::ggplot(box_dt, ggplot2::aes(x = sample, y = expr, fill = group)) +
  ggplot2::geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.35, width = 0.65, linewidth = 0.4) +
  ggplot2::scale_fill_manual(values = grp_cols) +
  ggplot2::labs(
    title = sprintf("Normalized Distribution (%s)", transform_used),
    x = NULL, y = "Normalized Expression",
    fill = if (has_group) opts$group_col else "Group"
  ) +
  theme_phi(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

p_overview <- p_lib + p_box + patchwork::plot_layout(guides = "collect")
save_ggplot(p_overview, qc_overview_png, width = 11.4, height = 4.8)

# 4. Correlation heatmap (pheatmap with dual-factor annotations)
corr_png <- file.path(outdir, "sample-correlation-heatmap.png")
ann_col <- if (has_group && has_shape) {
  df_a <- data.frame(Group = groups, Secondary = shapes, row.names = colnames(norm_mat))
  colnames(df_a) <- c(opts$group_col, shape_col_used)
  df_a
} else if (has_group) {
  df_a <- data.frame(Group = groups, row.names = colnames(norm_mat))
  colnames(df_a) <- opts$group_col
  df_a
} else {
  NA
}
open_png_device(corr_png, width = 7.2, height = 6.4)
pheatmap::pheatmap(
  corr_mat,
  annotation_col = ann_col,
  display_numbers = ncol(norm_mat) <= 15L,
  number_format = "%.2f",
  color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9L, "RdYlBu")))(100L),
  main = "Sample-to-Sample Pearson Correlation"
)
invisible(grDevices::dev.off())

inputs_used <- c(opts$input, opts$metadata %||% "")
params_used <- list(
  transform = transform_used,
  top_var = n_top,
  min_corr_outlier = opts$min_corr_outlier,
  group_col = opts$group_col,
  shape_col = shape_col_used
)

artifacts <- list(
  write_artifact(qc_tsv, "rna_qc", "Per-sample QC metrics and PCA coordinates", inputs = inputs_used, parameters = params_used, shape = dim(qc_df)),
  write_artifact(pca_png, "rna_qc", "Two-factor PCA and variance scree plot", inputs = inputs_used, parameters = params_used),
  write_artifact(qc_overview_png, "rna_qc", "Sample library size and normalized expression distributions", inputs = inputs_used, parameters = params_used),
  write_artifact(corr_png, "rna_qc", "Sample-to-sample Pearson correlation heatmap", inputs = inputs_used, parameters = params_used)
)

emit(list(
  tool = "rna_qc",
  n_samples = as.integer(ncol(norm_mat)),
  n_genes = as.integer(nrow(norm_mat)),
  inferred_value_kind = value_kind,
  transform = transform_used,
  two_factor_pca = isTRUE(has_group && has_shape),
  pca_variance_explained = as.list(pca_var_list),
  flagged_outliers = as.list(flagged),
  outputs = list(
    qc_table = qc_tsv,
    pca_figure = pca_png,
    qc_overview_figure = qc_overview_png,
    correlation_heatmap = corr_png
  ),
  artifacts = artifacts
))
