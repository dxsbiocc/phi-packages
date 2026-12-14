#!/usr/bin/env Rscript
# Clustered heatmap of top-variable or top-differential metabolomics features.

suppressPackageStartupMessages({
  library(pheatmap)
})

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Preprocessed feature matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV for column group annotations"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Group column in metadata (default group)"),
  list(flag = "--univariate_table", dest = "univariate_table", type = "character", default = NULL,
       help = "Optional univariate_results.tsv to rank features by padj/pvalue instead of variance"),
  list(flag = "--top_n", dest = "top_n", type = "integer", default = 50L,
       help = "Number of top features to display (default 50)"),
  list(flag = "--cluster_rows", dest = "cluster_rows", type = "logical", default = TRUE,
       help = "Cluster rows hierarchically (default true)"),
  list(flag = "--cluster_cols", dest = "cluster_cols", type = "logical", default = TRUE,
       help = "Cluster columns hierarchically (default true)"),
  list(flag = "--exclude_qc", dest = "exclude_qc", type = "logical", default = TRUE,
       help = "Exclude QC and blank samples from heatmap (default true)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for heatmap PNG")
), description = "Generate z-score clustered heatmap of top variable or differential metabolites")

ft <- read_feature_table(opts$input)
mat <- ft$intensity_mat

meta_obj <- if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  read_metadata_table(opts$metadata, opts$sample_col)
} else {
  NULL
}

qc_info <- detect_qc_blank(
  colnames(mat),
  meta_df = if (!is.null(meta_obj)) meta_obj$df else NULL,
  sample_col = if (!is.null(meta_obj)) meta_obj$sample_col else NULL,
  group_col = opts$group_col
)
if (isTRUE(opts$exclude_qc) && length(qc_info$bio) >= 2L) {
  mat <- mat[, qc_info$bio, drop = FALSE]
}
if (ncol(mat) < 2L || nrow(mat) < 2L) {
  fail("Need at least 2 features and 2 samples for heatmap plotting.")
}

# Select top features
rank_by <- "variance"
if (!is.null(opts$univariate_table) && nzchar(opts$univariate_table)) {
  ut <- read_table_auto(opts$univariate_table)
  if ("feature_id" %in% colnames(ut) && "pvalue" %in% colnames(ut)) {
    ut <- ut[ut$feature_id %in% rownames(mat), , drop = FALSE]
    ord_u <- order(ifelse(is.na(ut$padj), 1, ut$padj), ifelse(is.na(ut$pvalue), 1, ut$pvalue))
    sel_ids <- head(as.character(ut$feature_id[ord_u]), max(2L, as.integer(opts$top_n)))
    rank_by <- "univariate_padj"
  } else {
    sel_ids <- character(0)
  }
} else {
  sel_ids <- character(0)
}

if (length(sel_ids) < 2L) {
  vars <- apply(mat, 1L, stats::var, na.rm = TRUE)
  vars[!is.finite(vars)] <- -1
  sel_ids <- rownames(mat)[head(order(-vars), min(nrow(mat), max(2L, as.integer(opts$top_n))))]
  rank_by <- "variance"
}

sub_mat <- mat[sel_ids, , drop = FALSE]
# Replace any stray NA with row median
for (i in seq_len(nrow(sub_mat))) {
  na_i <- !is.finite(sub_mat[i, ])
  if (any(na_i)) {
    sub_mat[i, na_i] <- stats::median(sub_mat[i, !na_i], na.rm = TRUE)
  }
}
# Row z-score scaling clamped to [-3, 3]
row_sd <- apply(sub_mat, 1L, stats::sd)
keep_nz <- is.finite(row_sd) & row_sd > 0
if (sum(keep_nz) < 2L) fail("Fewer than 2 non-constant features available for heatmap.")
sub_mat <- sub_mat[keep_nz, , drop = FALSE]
zmat <- t(scale(t(sub_mat)))
zmat[zmat > 3] <- 3
zmat[zmat < -3] <- -3

# Column annotation
ann_col <- NULL
ann_colors <- NULL
if (!is.null(meta_obj) && (opts$group_col %in% colnames(meta_obj$df))) {
  idx <- match(colnames(zmat), meta_obj$df[[meta_obj$sample_col]])
  grps <- as.character(meta_obj$df[[opts$group_col]][idx])
  grps[is.na(grps)] <- "unknown"
  ann_col <- data.frame(Group = grps, row.names = colnames(zmat), stringsAsFactors = FALSE)
  ug <- unique(grps)
  pal <- phi_palette(length(ug), "Prism")
  names(pal) <- ug
  ann_colors <- list(Group = pal)
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(opts$output_dir, "feature_heatmap.png")
h_in <- max(5.5, min(14.0, 0.18 * nrow(zmat) + 2.5))
w_in <- max(6.5, min(14.0, 0.30 * ncol(zmat) + 3.5))

open_png_device(out_path, width = w_in, height = h_in, res = 300)
pheatmap::pheatmap(
  zmat,
  color = grDevices::colorRampPalette(c("#1d6996", "#f8fafc", "#cc503e"))(101),
  breaks = seq(-3, 3, length.out = 102),
  cluster_rows = isTRUE(opts$cluster_rows),
  cluster_cols = isTRUE(opts$cluster_cols),
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_rownames = nrow(zmat) <= 60L,
  fontsize_row = 7.5,
  fontsize_col = 8.5,
  border_color = NA,
  main = sprintf("Top %d Features (ranked by %s, row z-score)", nrow(zmat), rank_by)
)
grDevices::dev.off()

artifacts <- list(
  heatmap = write_artifact(
    out_path, tool = "mb_plot", title = "Clustered feature intensity heatmap",
    inputs = opts$input,
    parameters = list(top_n = nrow(zmat), rank_by = rank_by, cluster_rows = opts$cluster_rows, cluster_cols = opts$cluster_cols)
  )
)

emit(list(
  tool = "mb_plot",
  n_features_plotted = as.integer(nrow(zmat)),
  n_samples_plotted = as.integer(ncol(zmat)),
  rank_by = rank_by,
  artifacts = artifacts
))
