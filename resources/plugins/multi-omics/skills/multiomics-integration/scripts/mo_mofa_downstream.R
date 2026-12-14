#!/usr/bin/env Rscript
# mo_mofa_downstream.R — Lightweight R/Bioconductor MOFA2 downstream interpretation
# on a pre-trained HDF5 model produced by the `local/modules/mofa2-train` wrapper.
# Never invokes Python/basilisk training inside the plugin.

suppressPackageStartupMessages({
  library(MOFA2)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--model_hdf5", dest = "model_hdf5", type = "character", default = NULL,
       help = "Path to pre-trained MOFA2 HDF5 model (from local/modules/mofa2-train wrapper)"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV to attach for factor-covariate correlation"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Comma-separated metadata covariates to correlate against MOFA factors"),
  list(flag = "--top_weights", dest = "top_weights", type = "integer", default = 20L,
       help = "Top signed feature weights to export per view and factor (default 20)"),
  list(flag = "--gsea_view", dest = "gsea_view", type = "character", default = NULL,
       help = "Optional view name (e.g. rna or protein with gene symbols) for factor-weight fgsea enrichment"),
  list(flag = "--species", dest = "species", type = "character", default = "Homo sapiens",
       help = "Species for msigdbr Hallmark GSEA (default 'Homo sapiens')"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mofa2_downstream",
       help = "Output directory")
), description = "Downstream MOFA2 analysis on a pre-trained HDF5 model (variance explained, covariates, weights, factor GSEA).")

if (is.null(opts$model_hdf5) || !file.exists(opts$model_hdf5)) {
  fail("--model_hdf5 is required and must exist. Train the HDF5 model first via wrapper 'local/modules/mofa2-train'.")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# load_data = FALSE avoids pulling raw multi-omics matrices into local RAM
model <- MOFA2::load_model(opts$model_hdf5, load_data = FALSE)

# Attach metadata if supplied
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- load_metadata(opts$metadata, opts$sample_col)
  cur_meta <- MOFA2::samples_metadata(model)
  scol <- attr(meta, "sample_col")
  meta$sample <- as.character(meta[[scol]])
  merged_meta <- merge(cur_meta[, intersect(c("sample", "group"), colnames(cur_meta)), drop = FALSE],
                       meta[, setdiff(colnames(meta), "group"), drop = FALSE],
                       by = "sample", all.x = TRUE, sort = FALSE)
  merged_meta <- merged_meta[match(cur_meta$sample, merged_meta$sample), , drop = FALSE]
  MOFA2::samples_metadata(model) <- merged_meta
}

# 1. Variance explained (R2 %)
r2_list <- MOFA2::get_variance_explained(model)
r2_rows <- list()
for (g in names(r2_list$r2_per_factor)) {
  mat <- r2_list$r2_per_factor[[g]]
  for (f_nm in rownames(mat)) {
    for (v_nm in colnames(mat)) {
      r2_rows[[length(r2_rows) + 1L]] <- data.frame(
        group = g, factor = f_nm, view = v_nm, r2_pct = round(as.numeric(mat[f_nm, v_nm]), 4),
        stringsAsFactors = FALSE
      )
    }
  }
}
r2_df <- do.call(rbind, r2_rows)
r2_tsv <- file.path(opts$output_dir, "mofa2_variance_explained.tsv")
data.table::fwrite(r2_df, r2_tsv, sep = "\t")

# 2. Factor scores Z
z_df <- MOFA2::get_factors(model, as.data.frame = TRUE)
z_wide <- tidyr::pivot_wider(z_df, names_from = "factor", values_from = "value")
z_tsv <- file.path(opts$output_dir, "mofa2_factor_scores.tsv")
data.table::fwrite(z_wide, z_tsv, sep = "\t")

# 3. Top signed feature weights W
w_df <- MOFA2::get_weights(model, as.data.frame = TRUE)
top_w_list <- split(w_df, list(w_df$view, w_df$factor), drop = TRUE)
top_w_df <- do.call(rbind, lapply(top_w_list, function(sub) {
  head(sub[order(abs(sub$value), decreasing = TRUE), , drop = FALSE], as.integer(opts$top_weights))
}))
w_tsv <- file.path(opts$output_dir, "mofa2_top_weights.tsv")
data.table::fwrite(top_w_df, w_tsv, sep = "\t")

artifacts <- list(
  variance_explained_tsv = write_artifact(r2_tsv, tool = "mo_mofa_downstream.R",
                                          title = "MOFA2 Variance Explained (R2 %)", inputs = opts$model_hdf5),
  factor_scores_tsv = write_artifact(z_tsv, tool = "mo_mofa_downstream.R",
                                     title = "MOFA2 Factor Scores", inputs = opts$model_hdf5),
  top_weights_tsv = write_artifact(w_tsv, tool = "mo_mofa_downstream.R",
                                   title = "MOFA2 Top Signed Feature Weights", inputs = opts$model_hdf5)
)

# 4. Variance explained plot
p_r2 <- MOFA2::plot_variance_explained(model, plot_total = FALSE) + theme_phi(base_size = 10)
r2_png <- file.path(opts$output_dir, "mofa2_variance_explained.png")
save_png(p_r2, r2_png, width = 8.5, height = 5.5)
artifacts$variance_explained_png <- write_artifact(
  r2_png, tool = "mo_mofa_downstream.R", title = "MOFA2 Variance Explained Heatmap", inputs = opts$model_hdf5
)

# 5. Factor-covariate correlation (if metadata + covariates provided)
cov_summary <- NULL
cov_cols <- split_csv_arg(opts$covariates)
if (length(cov_cols) > 0L) {
  sm <- MOFA2::samples_metadata(model)
  valid_covs <- intersect(cov_cols, colnames(sm))
  if (length(valid_covs) > 0L) {
    cov_res <- tryCatch(
      MOFA2::correlate_factors_with_covariates(model, covariates = valid_covs, plot = "log_pval", return_data = TRUE),
      error = function(e) NULL
    )
    if (!is.null(cov_res)) {
      cov_df <- cbind(data.frame(factor = rownames(cov_res), stringsAsFactors = FALSE), as.data.frame(cov_res))
      cov_tsv <- file.path(opts$output_dir, "mofa2_factor_covariate_log10p.tsv")
      data.table::fwrite(cov_df, cov_tsv, sep = "\t")
      artifacts$covariate_corr_tsv <- write_artifact(
        cov_tsv, tool = "mo_mofa_downstream.R", title = "MOFA2 Factor-Covariate -log10(p) Table",
        inputs = c(opts$model_hdf5, opts$metadata)
      )
      cov_summary <- list(covariates_tested = as.list(valid_covs), max_neg_log10_p = round(max(as.matrix(cov_res), na.rm = TRUE), 3))
    }
  }
}

# 6. Optional Hallmark fgsea enrichment on factor weights for a gene-symbol view
gsea_summary <- NULL
if (!is.null(opts$gsea_view) && nzchar(opts$gsea_view) && (opts$gsea_view %in% MOFA2::views_names(model))) {
  require_pkg("fgsea")
  require_pkg("msigdbr")
  msig <- msigdbr::msigdbr(species = opts$species, category = "H")
  pathways <- split(msig$gene_symbol, msig$gs_name)
  w_mat <- MOFA2::get_weights(model, views = opts$gsea_view)[[1L]]
  gsea_rows <- list()
  for (fk in colnames(w_mat)) {
    stats_vec <- w_mat[, fk]
    stats_vec <- stats_vec[is.finite(stats_vec)]
    stats_vec <- sort(stats_vec, decreasing = TRUE)
    if (length(stats_vec) >= 20L) {
      fg <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pathways, stats = stats_vec, minSize = 10L, maxSize = 500L))
      if (nrow(fg) > 0L) {
        fg_sub <- data.frame(
          factor = fk, pathway = fg$pathway, NES = round(fg$NES, 4),
          pvalue = signif(fg$pval, 4), padj = signif(fg$padj, 4), size = fg$size,
          stringsAsFactors = FALSE
        )
        gsea_rows[[length(gsea_rows) + 1L]] <- fg_sub
      }
    }
  }
  if (length(gsea_rows) > 0L) {
    gsea_df <- do.call(rbind, gsea_rows)
    gsea_df <- gsea_df[order(gsea_df$padj, -abs(gsea_df$NES)), , drop = FALSE]
    gsea_tsv <- file.path(opts$output_dir, "mofa2_factor_hallmark_gsea.tsv")
    data.table::fwrite(gsea_df, gsea_tsv, sep = "\t")
    artifacts$factor_gsea_tsv <- write_artifact(
      gsea_tsv, tool = "mo_mofa_downstream.R", title = "MOFA2 Factor Hallmark GSEA Results",
      inputs = opts$model_hdf5
    )
    gsea_summary <- list(
      view = opts$gsea_view,
      n_tested = nrow(gsea_df),
      n_sig_fdr05 = sum(gsea_df$padj <= 0.05, na.rm = TRUE)
    )
  }
}

emit(list(
  tool = "mo_mofa_downstream.R",
  model_hdf5 = opts$model_hdf5,
  views = as.list(MOFA2::views_names(model)),
  groups = as.list(MOFA2::groups_names(model)),
  n_factors = as.integer(MOFA2::get_dimensions(model)$K),
  n_samples_total = sum(MOFA2::get_dimensions(model)$N),
  covariate_association = cov_summary,
  factor_gsea = gsea_summary,
  artifacts = artifacts
))
