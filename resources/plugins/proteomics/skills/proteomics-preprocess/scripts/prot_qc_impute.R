#!/usr/bin/env Rscript
# prot_qc_impute.R — Contaminant removal, log2 transform, group-aware completeness
# filtering, normalization (limma quantile or median centering), MNAR/MAR imputation
# (MinProb left-censored or impute::impute.knn), ComBat/removeBatchEffect batch
# adjustment, and publication-grade QC + two-factor PCA plots.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("limma")
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL),
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition"),
  list(flag = "--min_valid_frac", dest = "min_valid_frac", type = "double", default = 0.5),
  list(flag = "--filter_mode", dest = "filter_mode", type = "character", default = "in_at_least_one_group"),
  list(flag = "--normalization", dest = "normalization", type = "character", default = "median"),
  list(flag = "--imputation", dest = "imputation", type = "character", default = "minprob"),
  list(flag = "--downshift", dest = "downshift", type = "double", default = 1.8),
  list(flag = "--width", dest = "width", type = "double", default = 0.3),
  list(flag = "--knn_k", dest = "knn_k", type = "integer", default = 5L),
  list(flag = "--batch_col", dest = "batch_col", type = "character", default = NULL),
  list(flag = "--batch_method", dest = "batch_method", type = "character", default = "auto"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Proteomics QC, normalization, MNAR/MAR imputation, ComBat batch correction, and PCA")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(as.integer(opts$seed))

df <- read_table(opts$input)
det <- detect_prot_columns(df, opts$id_col)
keep_nc <- !is_contaminant_row(df, det$id_col)
df <- df[keep_nc, , drop = FALSE]

ids <- make.unique(trimws(as.character(df[[det$id_col]])))
mat <- as.matrix(apply(df[, det$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
rownames(mat) <- ids
colnames(mat) <- det$clean_names
mat[mat <= 0] <- NA_real_

if (infer_prot_scale(mat) == "raw_intensity") mat <- log2(mat)

# Align metadata if supplied
meta_aligned <- data.frame(sample = colnames(mat), group = "All", batch = NA_character_, stringsAsFactors = FALSE)
has_meta <- !is.null(opts$metadata) && nzchar(opts$metadata) && file.exists(opts$metadata)
if (has_meta) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
  idx <- match(colnames(mat), as.character(meta[[scol]]))
  if (opts$group_col %in% colnames(meta)) meta_aligned$group <- ifelse(is.na(idx), "Unmatched", as.character(meta[[opts$group_col]][idx]))
  if (!is.null(opts$batch_col) && opts$batch_col %in% colnames(meta)) meta_aligned$batch <- ifelse(is.na(idx), NA_character_, as.character(meta[[opts$batch_col]][idx]))
}

# 1. Valid-value completeness filtering
if (opts$filter_mode == "in_at_least_one_group" && has_meta && length(unique(meta_aligned$group)) >= 2L) {
  grps <- unique(meta_aligned$group)
  keep_mat <- sapply(grps, function(g) rowMeans(is.finite(mat[, meta_aligned$group == g, drop = FALSE])) >= opts$min_valid_frac)
  keep_rows <- apply(keep_mat, 1L, any)
} else {
  keep_rows <- rowMeans(is.finite(mat)) >= opts$min_valid_frac
}
mat <- mat[keep_rows, , drop = FALSE]
if (nrow(mat) < 10L) fail(paste0("Too few proteins retained after filtering (n=", nrow(mat), ")."))

# 2. Normalization on log2 scale
norm_m <- tolower(trimws(opts$normalization))
if (norm_m == "median") {
  meds <- apply(mat, 2L, stats::median, na.rm = TRUE)
  mat <- sweep(mat, 2L, meds - stats::median(meds, na.rm = TRUE), "-")
} else if (norm_m == "quantile") {
  mat <- limma::normalizeBetweenArrays(mat, method = "quantile")
}

# 3. Missing-value imputation
imp_m <- tolower(trimws(opts$imputation))
n_imputed <- sum(!is.finite(mat))
if (imp_m == "minprob" && n_imputed > 0L) {
  for (j in seq_len(ncol(mat))) {
    col_v <- mat[, j]
    miss <- !is.finite(col_v)
    if (any(miss)) {
      obs <- col_v[!miss]
      mu <- mean(obs) - opts$downshift * stats::sd(obs)
      sd_draw <- max(1e-4, opts$width * stats::sd(obs))
      mat[miss, j] <- stats::rnorm(sum(miss), mean = mu, sd = sd_draw)
    }
  }
} else if (imp_m == "knn" && n_imputed > 0L) {
  require_pkg("impute")
  mat <- impute::impute.knn(mat, k = max(2L, as.integer(opts$knn_k)))$data
}

# 4. Optional Batch Correction (sva::ComBat or limma::removeBatchEffect)
bm <- tolower(trimws(opts$batch_method))
has_batch <- !is.null(opts$batch_col) && any(!is.na(meta_aligned$batch)) && length(unique(meta_aligned$batch[!is.na(meta_aligned$batch)])) >= 2L
batch_applied <- "none"
if (has_batch && bm != "none" && all(is.finite(mat))) {
  if (bm %in% c("auto", "combat") && requireNamespace("sva", quietly = TRUE)) {
    mod <- if (length(unique(meta_aligned$group)) >= 2L) stats::model.matrix(~ factor(meta_aligned$group)) else NULL
    mat <- sva::ComBat(dat = mat, batch = factor(meta_aligned$batch), mod = mod, par.prior = TRUE)
    batch_applied <- "combat"
  } else {
    design <- if (length(unique(meta_aligned$group)) >= 2L) stats::model.matrix(~ factor(meta_aligned$group)) else matrix(1, nrow = ncol(mat), ncol = 1L)
    mat <- limma::removeBatchEffect(mat, batch = factor(meta_aligned$batch), design = design)
    batch_applied <- "limma_removeBatchEffect"
  }
}

out_tsv <- file.path(opts$output_dir, "processed_matrix.tsv")
write_tsv(cbind(data.frame(protein_id = rownames(mat), stringsAsFactors = FALSE), round(as.data.frame(mat, check.names = FALSE), 5)), out_tsv)

qc_df <- data.frame(
  sample = colnames(mat),
  group = meta_aligned$group,
  batch = meta_aligned$batch,
  median_log2 = round(apply(mat, 2L, stats::median, na.rm = TRUE), 4),
  sd_log2 = round(apply(mat, 2L, stats::sd, na.rm = TRUE), 4),
  stringsAsFactors = FALSE
)
qc_tsv <- file.path(opts$output_dir, "sample_qc.tsv")
write_tsv(qc_df, qc_tsv)

# Dual-panel QC figure: Boxplot + Two-factor PCA
box_df <- data.frame(
  sample = rep(colnames(mat), each = nrow(mat)),
  group = rep(meta_aligned$group, each = nrow(mat)),
  log2_int = as.numeric(mat),
  stringsAsFactors = FALSE
)
box_df <- box_df[is.finite(box_df$log2_int), , drop = FALSE]
pal <- phi_palette(length(unique(meta_aligned$group)))

p1 <- ggplot2::ggplot(box_df, ggplot2::aes(x = sample, y = log2_int, fill = group)) +
  ggplot2::geom_boxplot(outlier.size = 0.4, linewidth = 0.4) +
  ggplot2::scale_fill_manual(values = pal) +
  ggplot2::labs(title = paste0("Normalized Log2 Intensities (", norm_m, ")"), x = NULL, y = "Log2 Intensity", fill = "Group") +
  theme_phi(base_size = 9) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom")

pca_mat <- mat[apply(mat, 1L, function(r) all(is.finite(r)) && stats::var(r) > 0), , drop = FALSE]
pca <- stats::prcomp(t(pca_mat), center = TRUE, scale. = FALSE)
ve <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 2)
pca_df <- data.frame(sample = colnames(mat), PC1 = pca$x[, 1L], PC2 = if (ncol(pca$x) >= 2L) pca$x[, 2L] else 0,
                     group = meta_aligned$group, batch = ifelse(is.na(meta_aligned$batch), "None", meta_aligned$batch))
p2 <- if (has_batch) {
  ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = group, shape = batch)) + ggplot2::geom_point(size = 3.2)
} else {
  ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = group)) + ggplot2::geom_point(size = 3.2)
}
p2 <- p2 + ggplot2::scale_color_manual(values = pal) +
  ggplot2::labs(title = paste0("Proteome PCA (batch: ", batch_applied, ")"),
                x = paste0("PC1 (", ve[[1L]], "%)"), y = paste0("PC2 (", if (length(ve) >= 2L) ve[[2L]] else 0, "%)"),
                color = "Group", shape = "Batch") +
  theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "prot_qc_pca.png")
save_ggplot(p1 + p2, fig_path, width = 12.0, height = 5.4)

art <- write_artifact(out_tsv, "prot_qc_impute", "Processed Log2 Proteomics Matrix", inputs = opts$input)

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  n_proteins_retained = nrow(mat),
  n_samples = ncol(mat),
  normalization = norm_m,
  imputation = imp_m,
  n_values_imputed = n_imputed,
  batch_correction = batch_applied,
  processed_matrix_tsv = normalizePath(out_tsv, mustWork = FALSE),
  sample_qc_tsv = normalizePath(qc_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
