#!/usr/bin/env Rscript
# meth_qc.R — Global DNA methylation QC on beta/M-value matrix:
# per-sample hypo/intermediate/hyper fractions, missingness, logit M-value PCA
# (two-factor color/shape support), optional EpiDISH blood/epithelial cell-type
# deconvolution, and dual-panel publication-grade QC figure.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--matrix", dest = "matrix", type = "character", required = TRUE),
  list(flag = "--coverage_matrix", dest = "coverage_matrix", type = "character", default = NULL),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--shape_col", dest = "shape_col", type = "character", default = NULL),
  list(flag = "--run_epidish", dest = "run_epidish", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "DNA methylation global QC, logit M-value PCA, and optional EpiDISH cell deconvolution")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
mm <- read_meth_matrix(opts$matrix)
beta_mat <- if (mm$scale == "m_value") m_to_beta(mm$mat) else mm$mat
m_mat <- if (mm$scale == "m_value") mm$mat else beta_to_m(mm$mat)

samples <- colnames(beta_mat)
qc_df <- data.frame(
  sample = samples,
  mean_beta = round(colMeans(beta_mat, na.rm = TRUE), 4),
  median_beta = round(apply(beta_mat, 2L, stats::median, na.rm = TRUE), 4),
  hypo_frac_lt02 = round(colMeans(beta_mat < 0.2, na.rm = TRUE), 4),
  inter_frac_02_08 = round(colMeans(beta_mat >= 0.2 & beta_mat <= 0.8, na.rm = TRUE), 4),
  hyper_frac_gt08 = round(colMeans(beta_mat > 0.8, na.rm = TRUE), 4),
  missing_pct = round(100 * colMeans(!is.finite(beta_mat)), 3),
  stringsAsFactors = FALSE
)

if (!is.null(opts$coverage_matrix) && nzchar(opts$coverage_matrix) && file.exists(opts$coverage_matrix)) {
  cov_df <- read_table(opts$coverage_matrix)
  cov_m <- as.matrix(apply(cov_df[, -1L, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
  matched_c <- intersect(samples, colnames(cov_m))
  if (length(matched_c) > 0L) {
    med_cov <- setNames(apply(cov_m[, matched_c, drop = FALSE], 2L, stats::median, na.rm = TRUE), matched_c)
    qc_df$median_coverage <- round(unname(med_cov[samples]), 2)
  }
}

# Attach metadata
meta_aligned <- data.frame(sample = samples, group = "All", shape_var = "All", stringsAsFactors = FALSE)
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
  idx <- match(samples, as.character(meta[[scol]]))
  if (!is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
    meta_aligned$group <- ifelse(is.na(idx), "Unmatched", as.character(meta[[opts$group_col]][idx]))
    qc_df$group <- meta_aligned$group
  }
  if (!is.null(opts$shape_col) && opts$shape_col %in% colnames(meta)) {
    meta_aligned$shape_var <- ifelse(is.na(idx), "Unmatched", as.character(meta[[opts$shape_col]][idx]))
  }
}

# Logit M-value PCA on top 10,000 most variable CpGs (row-median imputed for NA)
m_imp <- m_mat
row_meds <- apply(m_imp, 1L, stats::median, na.rm = TRUE)
na_pos <- which(!is.finite(m_imp), arr.ind = TRUE)
if (nrow(na_pos) > 0L) m_imp[na_pos] <- row_meds[na_pos[, 1L]]
rv <- apply(m_imp, 1L, stats::var, na.rm = TRUE)
top_n <- min(10000L, sum(is.finite(rv) & rv > 0))
top_idx <- order(rv, decreasing = TRUE)[seq_len(top_n)]
pca <- stats::prcomp(t(m_imp[top_idx, , drop = FALSE]), center = TRUE, scale. = FALSE)
ve <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 2)

pca_df <- data.frame(
  sample = samples,
  PC1 = pca$x[, 1L],
  PC2 = if (ncol(pca$x) >= 2L) pca$x[, 2L] else 0,
  group = meta_aligned$group,
  shape_var = meta_aligned$shape_var,
  stringsAsFactors = FALSE
)
dist_pc <- sqrt((pca_df$PC1 - stats::median(pca_df$PC1))^2 + (pca_df$PC2 - stats::median(pca_df$PC2))^2)
mad_d <- stats::mad(dist_pc)
qc_df$pca_outlier <- if (is.finite(mad_d) && mad_d > 0) dist_pc > (stats::median(dist_pc) + 3.5 * mad_d) else FALSE

qc_tsv <- file.path(opts$output_dir, "sample_qc.tsv")
write_tsv(qc_df, qc_tsv)

# Optional EpiDISH cell-type deconvolution for Illumina cg* probes
epidish_tsv <- NULL
if (opts$run_epidish && requireNamespace("EpiDISH", quietly = TRUE)) {
  data("centDHSbloodDMC.m", package = "EpiDISH", envir = environment())
  if (length(intersect(rownames(beta_mat), rownames(centDHSbloodDMC.m))) >= 30L) {
    ed <- EpiDISH::epidish(beta.m = beta_mat, ref.m = centDHSbloodDMC.m, method = "RPC")
    ed_df <- cbind(data.frame(sample = rownames(ed$estF), stringsAsFactors = FALSE), round(as.data.frame(ed$estF), 4))
    epidish_tsv <- file.path(opts$output_dir, "epidish_cell_fractions.tsv")
    write_tsv(ed_df, epidish_tsv)
  }
}

# Dual-panel plot: (1) Beta density distribution, (2) M-value PCA
set.seed(42L)
sub_rows <- sample(seq_len(nrow(beta_mat)), min(25000L, nrow(beta_mat)))
dens_df <- data.frame(
  beta = as.numeric(beta_mat[sub_rows, , drop = FALSE]),
  sample = rep(samples, each = length(sub_rows)),
  group = rep(meta_aligned$group, each = length(sub_rows)),
  stringsAsFactors = FALSE
)
dens_df <- dens_df[is.finite(dens_df$beta), , drop = FALSE]
pal <- phi_palette(length(unique(meta_aligned$group)))

p1 <- ggplot2::ggplot(dens_df, ggplot2::aes(x = beta, group = sample, color = group)) +
  ggplot2::geom_density(linewidth = 0.6, alpha = 0.75) +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::labs(title = "Global Beta-Value Density", x = "Methylation Beta Value", y = "Density", color = "Group") +
  theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")

has_shape <- !is.null(opts$shape_col) && nzchar(opts$shape_col)
p2 <- if (has_shape) {
  ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = group, shape = shape_var)) +
    ggplot2::geom_point(size = 3.2, alpha = 0.9)
} else {
  ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = group)) +
    ggplot2::geom_point(size = 3.2, alpha = 0.9)
}
p2 <- p2 +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::labs(
    title = "Logit M-Value PCA (Top Variable CpGs)",
    x = paste0("PC1 (", ve[[1L]], "%)"),
    y = paste0("PC2 (", if (length(ve) >= 2L) ve[[2L]] else 0, "%)"),
    color = "Group", shape = opts$shape_col
  ) +
  theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "meth_qc.png")
save_ggplot(p1 + p2, fig_path, width = 11.4, height = 5.2)

art <- write_artifact(qc_tsv, "meth_qc", "DNA Methylation Sample QC Table", inputs = opts$matrix)

emit(list(
  matrix = normalizePath(opts$matrix, mustWork = FALSE),
  n_features = nrow(beta_mat),
  n_samples = ncol(beta_mat),
  n_pca_outliers = sum(qc_df$pca_outlier),
  pc1_var_pct = ve[[1L]],
  pc2_var_pct = if (length(ve) >= 2L) ve[[2L]] else 0,
  sample_qc_tsv = normalizePath(qc_tsv, mustWork = FALSE),
  epidish_tsv = if (!is.null(epidish_tsv)) normalizePath(epidish_tsv, mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
