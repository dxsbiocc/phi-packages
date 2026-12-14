#!/usr/bin/env Rscript
# mo_pair_assoc.R — Two-block Symmetric Procrustes (vegan::protest), Mantel (vegan::mantel),
# covariate-adjusted Partial Spearman feature-pair network, and igraph hub topology.

suppressPackageStartupMessages({
  library(vegan)
  library(igraph)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--matrix_x", dest = "matrix_x", type = "character", default = NULL,
       help = "Omics block X matrix (features x samples)"),
  list(flag = "--matrix_y", dest = "matrix_y", type = "character", default = NULL,
       help = "Omics block Y matrix (features x samples)"),
  list(flag = "--name_x", dest = "name_x", type = "character", default = "BlockX",
       help = "Display name for block X"),
  list(flag = "--name_y", dest = "name_y", type = "character", default = "BlockY",
       help = "Display name for block Y"),
  list(flag = "--transform_x", dest = "transform_x", type = "character", default = "none",
       help = "Transform for X: none|log2p1|clr|zscore"),
  list(flag = "--transform_y", dest = "transform_y", type = "character", default = "none",
       help = "Transform for Y: none|log2p1|clr|zscore"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional grouping column for plotting"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Comma-separated covariate columns for Partial Spearman adjustment (e.g. group,age,bmi)"),
  list(flag = "--max_features_x", dest = "max_features_x", type = "integer", default = 200L,
       help = "Top variable features from X for pairwise network (default 200)"),
  list(flag = "--max_features_y", dest = "max_features_y", type = "integer", default = 200L,
       help = "Top variable features from Y for pairwise network (default 200)"),
  list(flag = "--permutations", dest = "permutations", type = "integer", default = 999L,
       help = "Permutation count for vegan::protest and vegan::mantel (default 999)"),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "BH FDR cutoff for significant network edges"),
  list(flag = "--min_abs_r", dest = "min_abs_r", type = "double", default = 0.3,
       help = "Minimum |rho| for significant network edges"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/pair_assoc",
       help = "Output directory")
), description = "Two-block vegan Procrustes/Mantel coupling and covariate-adjusted Partial Spearman network.")

if (is.null(opts$matrix_x) || is.null(opts$matrix_y)) fail("--matrix_x and --matrix_y are required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mx <- read_matrix_table(opts$matrix_x)
my <- read_matrix_table(opts$matrix_y)
shared_s <- intersect(colnames(mx), colnames(my))
meta <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- load_metadata(opts$metadata, opts$sample_col)
  shared_s <- intersect(shared_s, rownames(meta))
}
n_samp <- length(shared_s)
if (n_samp < 6L) fail(paste0("At least 6 shared samples required (found ", n_samp, ")."))

mx <- impute_row_median(mx[, shared_s, drop = FALSE])
my <- impute_row_median(my[, shared_s, drop = FALSE])
mx <- transform_matrix(mx, opts$transform_x)
my <- transform_matrix(my, opts$transform_y)

# Remove zero-variance features
vx <- apply(mx, 1L, var, na.rm = TRUE)
vy <- apply(my, 1L, var, na.rm = TRUE)
mx <- mx[is.finite(vx) & vx > 0, , drop = FALSE]
my <- my[is.finite(vy) & vy > 0, , drop = FALSE]
if (nrow(mx) < 2L || nrow(my) < 2L) fail("Too few variable features after filtering.")

# 1. Global multivariate coupling: PCA -> vegan::protest + vegan::mantel
set.seed(42L)
n_pcs <- min(10L, n_samp - 1L, nrow(mx), nrow(my))
pca_x <- prcomp(t(mx), center = TRUE, scale. = TRUE, rank. = n_pcs)
pca_y <- prcomp(t(my), center = TRUE, scale. = TRUE, rank. = n_pcs)

prot <- vegan::protest(pca_x$x[, seq_len(min(2L, ncol(pca_x$x))), drop = FALSE],
                       pca_y$x[, seq_len(min(2L, ncol(pca_y$x))), drop = FALSE],
                       permutations = as.integer(opts$permutations))
dx <- dist(scale(t(mx)), method = "euclidean")
dy <- dist(scale(t(my)), method = "euclidean")
mant <- vegan::mantel(dx, dy, method = "spearman", permutations = as.integer(opts$permutations))

# 2. Feature-pair Spearman or Partial Spearman (rank-residualization via QR projection)
mx_net <- top_var_features(mx, opts$max_features_x)
my_net <- top_var_features(my, opts$max_features_y)

rx <- t(apply(mx_net, 1L, rank, ties.method = "average")) # features_x x samples
ry <- t(apply(my_net, 1L, rank, ties.method = "average")) # features_y x samples

cov_cols <- split_csv_arg(opts$covariates)
used_covs <- character(0)
net_method <- "spearman"
df_eff <- n_samp - 2L

if (!is.null(meta) && length(cov_cols) > 0L) {
  valid_covs <- intersect(cov_cols, colnames(meta))
  if (length(valid_covs) > 0L) {
    cov_df <- meta[shared_s, valid_covs, drop = FALSE]
    mm <- model.matrix(~ ., data = cov_df)
    if (nrow(mm) == n_samp && ncol(mm) < n_samp - 3L) {
      # Project out covariates from rank matrices (exact partial Spearman)
      qr_m <- qr(mm)
      rx <- t(qr.resid(qr_m, t(rx)))
      ry <- t(qr.resid(qr_m, t(ry)))
      used_covs <- valid_covs
      net_method <- "partial_spearman"
      df_eff <- n_samp - ncol(mm) - 1L
    }
  }
}

# Vectorized correlation matrix: features_x x features_y
cor_mat <- suppressWarnings(cor(t(rx), t(ry), use = "pairwise.complete.obs"))
cor_mat[!is.finite(cor_mat)] <- 0
r_clipped <- pmax(pmin(cor_mat, 0.999999), -0.999999)
t_stat <- r_clipped * sqrt(max(1, df_eff) / (1 - r_clipped^2))
p_mat <- 2 * pt(-abs(t_stat), df = max(1, df_eff))
fdr_vec <- p.adjust(as.vector(p_mat), method = "BH")

assoc_df <- data.frame(
  feature_x = rep(rownames(cor_mat), times = ncol(cor_mat)),
  feature_y = rep(colnames(cor_mat), each = nrow(cor_mat)),
  rho = as.vector(cor_mat),
  pvalue = as.vector(p_mat),
  fdr = fdr_vec,
  stringsAsFactors = FALSE
)
assoc_df <- assoc_df[order(assoc_df$fdr, -abs(assoc_df$rho)), , drop = FALSE]
sig_df <- assoc_df[assoc_df$fdr <= opts$fdr_cutoff & abs(assoc_df$rho) >= opts$min_abs_r, , drop = FALSE]

assoc_tsv <- file.path(opts$output_dir, "cross_block_associations.tsv")
sig_tsv <- file.path(opts$output_dir, "significant_network_edges.tsv")
data.table::fwrite(assoc_df, assoc_tsv, sep = "\t")
data.table::fwrite(sig_df, sig_tsv, sep = "\t")

# igraph bipartite hub analysis
hub_summary <- list()
if (nrow(sig_df) > 0L) {
  edges_g <- data.frame(
    from = paste0(opts$name_x, ":", sig_df$feature_x),
    to = paste0(opts$name_y, ":", sig_df$feature_y),
    weight = abs(sig_df$rho),
    sign = ifelse(sig_df$rho > 0, "positive", "negative"),
    stringsAsFactors = FALSE
  )
  g <- igraph::graph_from_data_frame(edges_g, directed = FALSE)
  deg <- sort(igraph::degree(g), decreasing = TRUE)
  top_hubs <- head(deg, 10L)
  hub_summary <- lapply(seq_along(top_hubs), function(i) {
    list(node = names(top_hubs)[[i]], degree = as.integer(top_hubs[[i]]))
  })
}

# Plot 1: Procrustes superimposition
proc_df <- data.frame(
  sample = shared_s,
  X1 = prot$X[, 1L], X2 = prot$X[, 2L],
  Y1 = prot$Yrot[, 1L], Y2 = prot$Yrot[, 2L],
  stringsAsFactors = FALSE
)
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  proc_df$Group <- factor(meta[shared_s, opts$group_col])
  p_proc <- ggplot(proc_df) +
    geom_segment(aes(x = X1, y = X2, xend = Y1, yend = Y2, color = Group),
                 arrow = arrow(length = unit(0.15, "cm")), alpha = 0.7, linewidth = 0.5) +
    geom_point(aes(x = X1, y = X2, color = Group), shape = 16, size = 2.4) +
    geom_point(aes(x = Y1, y = Y2, color = Group), shape = 17, size = 2.4) +
    scale_color_manual(values = PHI_PALETTE)
} else {
  p_proc <- ggplot(proc_df) +
    geom_segment(aes(x = X1, y = X2, xend = Y1, yend = Y2),
                 arrow = arrow(length = unit(0.15, "cm")), color = "#5D6D7E", alpha = 0.7, linewidth = 0.5) +
    geom_point(aes(x = X1, y = X2), color = "#1B4F72", shape = 16, size = 2.4) +
    geom_point(aes(x = Y1, y = Y2), color = "#C0392B", shape = 17, size = 2.4)
}
p_proc <- p_proc +
  labs(
    title = sprintf("Symmetric Procrustes: %s vs %s", opts$name_x, opts$name_y),
    subtitle = sprintf("Procrustes M2 = %.3f (r = %.3f, p = %.4f) | Mantel r = %.3f (p = %.4f)",
                       prot$ss, prot$t0, prot$signif, mant$statistic, mant$signif),
    x = "Procrustes Axis 1", y = "Procrustes Axis 2"
  ) +
  theme_phi()

# Plot 2: Top cross-block correlation barplot
top_edges <- head(assoc_df, 20L)
top_edges$pair <- paste0(top_edges$feature_x, " <-> ", top_edges$feature_y)
top_edges$dir <- ifelse(top_edges$rho >= 0, "Positive", "Negative")
p_bar <- ggplot(top_edges, aes(x = reorder(pair, abs(rho)), y = rho, fill = dir)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.25) +
  coord_flip() +
  scale_fill_manual(values = c(Positive = "#C0392B", Negative = "#1B4F72")) +
  labs(
    title = sprintf("Top Cross-Block Associations (%s)", net_method),
    subtitle = sprintf("Significant edges (FDR <= %.2f, |r| >= %.2f): %d",
                       opts$fdr_cutoff, opts$min_abs_r, nrow(sig_df)),
    x = NULL, y = "Spearman rho", fill = NULL
  ) +
  theme_phi(base_size = 10) +
  theme(legend.position = "top")

p_comb <- p_proc + p_bar + plot_layout(widths = c(1.1, 1.2))
png_path <- file.path(opts$output_dir, "procrustes_and_top_associations.png")
save_png(p_comb, png_path, width = 13, height = 5.8)

artifacts <- list(
  associations_tsv = write_artifact(assoc_tsv, tool = "mo_pair_assoc.R",
                                    title = "Cross-Block Feature Associations",
                                    inputs = c(opts$matrix_x, opts$matrix_y)),
  significant_edges_tsv = write_artifact(sig_tsv, tool = "mo_pair_assoc.R",
                                         title = "Significant Cross-Block Network Edges",
                                         inputs = c(opts$matrix_x, opts$matrix_y)),
  summary_png = write_artifact(png_path, tool = "mo_pair_assoc.R",
                               title = "Procrustes & Cross-Block Associations Plot",
                               inputs = c(opts$matrix_x, opts$matrix_y))
)

emit(list(
  tool = "mo_pair_assoc.R",
  n_shared_samples = n_samp,
  procrustes = list(
    m2 = round(prot$ss, 4),
    r = round(prot$t0, 4),
    pvalue = signif(prot$signif, 4),
    permutations = as.integer(opts$permutations)
  ),
  mantel = list(
    r = round(mant$statistic, 4),
    pvalue = signif(mant$signif, 4),
    permutations = as.integer(opts$permutations)
  ),
  network = list(
    method = net_method,
    covariates_adjusted = as.list(used_covs),
    n_pairs_tested = nrow(assoc_df),
    n_sig_edges = nrow(sig_df),
    top_hubs = hub_summary
  ),
  artifacts = artifacts
))
