#!/usr/bin/env Rscript
# mo_factor_integration.R — Block-balanced Multiple Factor Analysis (FactoMineR::MFA)
# across K >= 2 matched-sample modalities with 1/sigma_1(X_k) inertia normalization.

suppressPackageStartupMessages({
  library(FactoMineR)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--matrices", dest = "matrices", type = "character", default = NULL,
       help = "Comma-separated named matrices: name=path,name2=path2"),
  list(flag = "--transforms", dest = "transforms", type = "character", default = NULL,
       help = "Optional per-modality transforms: rna=zscore,microbiome=clr"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional grouping column for factor-group association & scatter plot"),
  list(flag = "--n_factors", dest = "n_factors", type = "integer", default = 5L,
       help = "Number of latent factors to extract (default 5)"),
  list(flag = "--max_features", dest = "max_features", type = "integer", default = 1000L,
       help = "Top variable features per modality (default 1000)"),
  list(flag = "--top_loadings", dest = "top_loadings", type = "integer", default = 20L,
       help = "Top signed feature loadings per modality per factor"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mfa",
       help = "Output directory")
), description = "Block-balanced Multiple Factor Analysis (FactoMineR::MFA) across 2+ omics modalities.")

if (is.null(opts$matrices) || !nzchar(opts$matrices)) fail("--matrices is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat_paths <- parse_named_matrices(opts$matrices)
mats_raw <- lapply(mat_paths, read_matrix_table)
mod_names <- names(mats_raw)

tx_map <- setNames(rep("zscore", length(mod_names)), mod_names)
if (!is.null(opts$transforms) && nzchar(opts$transforms)) {
  for (it in split_csv_arg(opts$transforms)) {
    pos <- regexpr("=", it, fixed = TRUE)[[1L]]
    if (pos >= 2L) {
      nm <- trimws(substr(it, 1L, pos - 1L))
      val <- trimws(substr(it, pos + 1L, nchar(it)))
      if (nm %in% mod_names) tx_map[[nm]] <- val
    }
  }
}

shared_s <- Reduce(intersect, lapply(mats_raw, colnames))
meta <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- load_metadata(opts$metadata, opts$sample_col)
  shared_s <- intersect(shared_s, rownames(meta))
}
n_samp <- length(shared_s)
if (n_samp < 6L) fail(paste0("MFA requires >=6 shared samples (found ", n_samp, ")."))

block_dfs <- list()
block_sizes <- integer(length(mod_names))
feat_origin <- data.frame(col_id = character(0), modality = character(0), feature = character(0), stringsAsFactors = FALSE)

for (idx in seq_along(mod_names)) {
  nm <- mod_names[[idx]]
  m <- impute_row_median(mats_raw[[nm]][, shared_s, drop = FALSE])
  v <- apply(m, 1L, var, na.rm = TRUE)
  m <- m[is.finite(v) & v > 0, , drop = FALSE]
  m <- top_var_features(m, opts$max_features)
  if (tx_map[[nm]] == "clr") {
    m <- transform_matrix(m, "clr")
    m <- transform_matrix(m, "zscore")
  } else {
    m <- transform_matrix(m, tx_map[[nm]])
  }
  df_t <- as.data.frame(t(m), check.names = FALSE)
  cids <- paste0(nm, "__", colnames(df_t))
  colnames(df_t) <- cids
  block_dfs[[nm]] <- df_t
  block_sizes[[idx]] <- ncol(df_t)
  feat_origin <- rbind(feat_origin, data.frame(col_id = cids, modality = nm, feature = rownames(m), stringsAsFactors = FALSE))
}

combined_df <- do.call(cbind, block_dfs)
rownames(combined_df) <- shared_s
ncp <- min(as.integer(opts$n_factors), n_samp - 1L, ncol(combined_df))

mfa_res <- FactoMineR::MFA(
  combined_df,
  group = block_sizes,
  type = rep("s", length(mod_names)),
  ncp = ncp,
  name.group = mod_names,
  graph = FALSE
)

# Factor scores
scores <- as.data.frame(mfa_res$ind$coord[, seq_len(ncp), drop = FALSE])
colnames(scores) <- paste0("Factor", seq_len(ncp))
scores_out <- cbind(data.frame(sample = shared_s, stringsAsFactors = FALSE), scores)
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  scores_out[[opts$group_col]] <- meta[shared_s, opts$group_col]
}
scores_tsv <- file.path(opts$output_dir, "shared_factor_scores.tsv")
data.table::fwrite(scores_out, scores_tsv, sep = "\t")

# Per-block variance explained (R2 of each block projected onto each factor)
ve_rows <- list()
for (nm in mod_names) {
  X_b <- as.matrix(block_dfs[[nm]])
  tot_ss <- sum(scale(X_b, center = TRUE, scale = FALSE)^2)
  for (k in seq_len(ncp)) {
    fk <- scores[[paste0("Factor", k)]]
    fk_c <- fk - mean(fk)
    denom <- sum(fk_c^2)
    if (denom > 0 && tot_ss > 0) {
      b_hat <- as.vector(crossprod(fk_c, scale(X_b, center = TRUE, scale = FALSE))) / denom
      pred <- outer(fk_c, b_hat)
      r2_pct <- 100 * sum(pred^2) / tot_ss
    } else {
      r2_pct <- 0
    }
    ve_rows[[length(ve_rows) + 1L]] <- data.frame(
      modality = nm, factor = paste0("Factor", k), r2_pct = round(r2_pct, 3), stringsAsFactors = FALSE
    )
  }
}
ve_df <- do.call(rbind, ve_rows)
ve_tsv <- file.path(opts$output_dir, "block_variance_explained.tsv")
data.table::fwrite(ve_df, ve_tsv, sep = "\t")

# Top signed feature loadings
load_mat <- mfa_res$quanti.var$coord[, seq_len(ncp), drop = FALSE]
colnames(load_mat) <- paste0("Factor", seq_len(ncp))
load_rows <- list()
for (k in seq_len(ncp)) {
  fk_nm <- paste0("Factor", k)
  for (nm in mod_names) {
    sub_idx <- which(feat_origin$modality == nm)
    if (length(sub_idx) == 0L) next
    cids <- feat_origin$col_id[sub_idx]
    if (all(cids %in% rownames(load_mat))) {
      vals <- load_mat[cids, fk_nm]
      feats_k <- feat_origin$feature[sub_idx]
    } else if (nrow(load_mat) == nrow(feat_origin)) {
      vals <- load_mat[sub_idx, fk_nm]
      feats_k <- feat_origin$feature[sub_idx]
    } else {
      cids_m <- make.names(cids)
      keep <- cids_m %in% rownames(load_mat)
      if (!any(keep)) next
      vals <- load_mat[cids_m[keep], fk_nm]
      feats_k <- feat_origin$feature[sub_idx][keep]
    }
    ord <- order(abs(vals), decreasing = TRUE)
    top_i <- head(ord, as.integer(opts$top_loadings))
    load_rows[[length(load_rows) + 1L]] <- data.frame(
      factor = fk_nm,
      modality = nm,
      feature = feats_k[top_i],
      loading = round(vals[top_i], 5),
      stringsAsFactors = FALSE
    )
  }
}
load_df <- do.call(rbind, load_rows)
load_tsv <- file.path(opts$output_dir, "top_feature_loadings.tsv")
data.table::fwrite(load_df, load_tsv, sep = "\t")

# Group associations (Kruskal-Wallis per factor)
group_assoc <- list()
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  grp <- factor(meta[shared_s, opts$group_col])
  if (nlevels(grp) >= 2L) {
    for (k in seq_len(ncp)) {
      fk_nm <- paste0("Factor", k)
      kw <- kruskal.test(scores[[fk_nm]] ~ grp)
      group_assoc[[fk_nm]] <- list(statistic = round(unname(kw$statistic), 4), pvalue = signif(kw$p.value, 4))
    }
  }
}

# Plots: Variance explained heatmap + Factor1 vs Factor2 scatter
ve_df$factor <- factor(ve_df$factor, levels = paste0("Factor", seq_len(ncp)))
p_ve <- ggplot(ve_df, aes(x = factor, y = modality, fill = r2_pct)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", r2_pct)), size = 3.4, fontface = "bold") +
  scale_fill_gradient(low = "#F7FAFC", high = "#1B4F72") +
  labs(title = "MFA Variance Explained (R2 %) per Modality", x = NULL, y = NULL, fill = "R2 (%)") +
  theme_phi()

if (ncp >= 2L) {
  if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
    p_sc <- ggplot(scores_out, aes(x = Factor1, y = Factor2, color = .data[[opts$group_col]])) +
      geom_point(size = 2.8, alpha = 0.9) +
      stat_ellipse(level = 0.68, linetype = "dashed", linewidth = 0.5) +
      scale_color_manual(values = PHI_PALETTE)
  } else {
    p_sc <- ggplot(scores_out, aes(x = Factor1, y = Factor2)) +
      geom_point(size = 2.8, color = "#1B4F72", alpha = 0.9)
  }
  p_sc <- p_sc +
    labs(
      title = "MFA Joint Latent Factor Space",
      subtitle = sprintf("Dim1: %.1f%% | Dim2: %.1f%% global inertia", mfa_res$eig[1, 2], mfa_res$eig[2, 2]),
      x = "Factor 1", y = "Factor 2"
    ) +
    theme_phi()
  p_comb <- p_ve + p_sc + plot_layout(widths = c(1.1, 1.2))
} else {
  p_comb <- p_ve
}
png_path <- file.path(opts$output_dir, "multiomics-mfa-factors.png")
save_png(p_comb, png_path, width = 12, height = 5.2)

artifacts <- list(
  factor_scores_tsv = write_artifact(scores_tsv, tool = "mo_factor_integration.R",
                                     title = "MFA Joint Factor Scores", inputs = unname(unlist(mat_paths))),
  variance_explained_tsv = write_artifact(ve_tsv, tool = "mo_factor_integration.R",
                                          title = "MFA Per-Modality Variance Explained", inputs = unname(unlist(mat_paths))),
  top_loadings_tsv = write_artifact(load_tsv, tool = "mo_factor_integration.R",
                                    title = "MFA Top Signed Feature Loadings", inputs = unname(unlist(mat_paths))),
  summary_png = write_artifact(png_path, tool = "mo_factor_integration.R",
                               title = "MFA Factor & Variance Explained Plot", inputs = unname(unlist(mat_paths)))
)

emit(list(
  tool = "mo_factor_integration.R",
  method = "FactoMineR::MFA",
  n_shared_samples = n_samp,
  n_modalities = length(mod_names),
  n_factors = ncp,
  global_eigenvalues_pct = round(as.numeric(mfa_res$eig[seq_len(ncp), 2L]), 3),
  group_associations = group_assoc,
  artifacts = artifacts
))
