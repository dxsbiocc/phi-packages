#!/usr/bin/env Rscript
# Multivariate metabolomics modeling: PCA, PLS-DA, and binary OPLS-DA (+ S-plot) via ropls.

suppressPackageStartupMessages({
  library(ggplot2)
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
       help = "Preprocessed feature matrix TSV/CSV (no NA values)"),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE,
       help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Biological group column in metadata (default group)"),
  list(flag = "--qc_label", dest = "qc_label", type = "character", default = NULL,
       help = "Explicit group label for pooled QC samples"),
  list(flag = "--blank_label", dest = "blank_label", type = "character", default = NULL,
       help = "Explicit group label for blank samples"),
  list(flag = "--include_qc_in_pca", dest = "include_qc_in_pca", type = "logical", default = TRUE,
       help = "Include pooled QC samples in unsupervised PCA (always excluded from PLS-DA/OPLS-DA)"),
  list(flag = "--method", dest = "method", type = "character", default = "auto",
       help = "Supervised method: auto (PCA+PLS-DA+binary OPLS-DA), pca, plsda, oplsda, both"),
  list(flag = "--scale", dest = "scale", type = "character", default = "pareto",
       help = "Feature scaling: pareto (default), uv (autoscaling), or center"),
  list(flag = "--n_comp", dest = "n_comp", type = "integer", default = 2L,
       help = "Number of PLS-DA predictive components (default 2)"),
  list(flag = "--n_ortho", dest = "n_ortho", type = "integer", default = 1L,
       help = "Number of OPLS-DA orthogonal components (default 1)"),
  list(flag = "--n_perm", dest = "n_perm", type = "integer", default = 50L,
       help = "Number of label permutations for R2Y/Q2 empirical p-values (default 50)"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L,
       help = "Random seed for cross-validation and permutations (default 42)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for scores, VIP tables, S-plot, and PNG figures")
), description = "Run PCA, PLS-DA, and binary OPLS-DA with VIP, Q2, permutation testing, and S-plot")

ft <- read_feature_table(opts$input)
mat <- ft$intensity_mat
meta <- read_metadata_table(opts$metadata, opts$sample_col)
mdf <- meta$df
scol <- meta$sample_col

if (!(opts$group_col %in% colnames(mdf))) {
  fail(sprintf("group_col '%s' not found in metadata.", opts$group_col))
}

common <- intersect(colnames(mat), mdf[[scol]])
if (length(common) < 3L) {
  fail(sprintf("Fewer than 3 matched samples between matrix and metadata (matched: %d).", length(common)))
}
mat <- mat[, common, drop = FALSE]
mdf <- mdf[match(common, mdf[[scol]]), , drop = FALSE]

if (any(!is.finite(mat))) {
  fail("Input matrix contains NA/Inf values. Run mb_preprocess.R to impute missing values first.")
}

qc_info <- detect_qc_blank(
  common, meta_df = mdf, sample_col = scol,
  group_col = opts$group_col, qc_label = opts$qc_label, blank_label = opts$blank_label
)

scale_mode <- tolower(opts$scale)
if (!(scale_mode %in% c("pareto", "uv", "center"))) {
  fail(sprintf("Unsupported --scale '%s' (use pareto, uv, or center)", opts$scale))
}

scale_matrix <- function(X, mode) {
  # X is samples x features
  mu <- colMeans(X)
  Xc <- sweep(X, 2L, mu, "-")
  if (mode == "center") return(Xc)
  sds <- apply(X, 2L, stats::sd)
  sds[!is.finite(sds) | sds == 0] <- 1.0
  denom <- if (mode == "pareto") sqrt(sds) else sds
  sweep(Xc, 2L, denom, "/")
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
artifacts <- list()
res <- list(tool = "mb_multivariate", scale = scale_mode)

# --- 1. Unsupervised PCA ----------------------------------------------------
pca_samples <- if (isTRUE(opts$include_qc_in_pca)) setdiff(common, qc_info$blank) else qc_info$bio
if (length(pca_samples) < 3L) fail("Fewer than 3 samples available for PCA.")
X_pca_raw <- t(mat[, pca_samples, drop = FALSE])
# Drop zero-variance features
v_pca <- apply(X_pca_raw, 2L, stats::var)
keep_v <- is.finite(v_pca) & v_pca > 0
if (sum(keep_v) < 2L) fail("Fewer than 2 variable features for PCA.")
X_pca <- scale_matrix(X_pca_raw[, keep_v, drop = FALSE], scale_mode)

pca_fit <- stats::prcomp(X_pca, center = FALSE, scale. = FALSE)
var_exp <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2)
n_pc <- min(5L, ncol(pca_fit$x))
pca_groups <- as.character(mdf[[opts$group_col]][match(pca_samples, mdf[[scol]])])

pca_scores_df <- cbind(
  data.frame(sample_id = pca_samples, group = pca_groups, stringsAsFactors = FALSE),
  as.data.frame(pca_fit$x[, seq_len(n_pc), drop = FALSE])
)
pca_load_df <- cbind(
  data.frame(feature_id = colnames(X_pca), stringsAsFactors = FALSE),
  as.data.frame(pca_fit$rotation[, seq_len(min(3L, ncol(pca_fit$rotation))), drop = FALSE])
)

pca_scores_path <- file.path(opts$output_dir, "pca_scores.tsv")
pca_load_path <- file.path(opts$output_dir, "pca_loadings.tsv")
pca_plot_path <- file.path(opts$output_dir, "pca_scores.png")
write_tsv_utf8(pca_scores_df, pca_scores_path)
write_tsv_utf8(pca_load_df, pca_load_path)

p_pca <- ggplot(pca_scores_df, aes(x = PC1, y = PC2, colour = group)) +
  geom_point(size = 3.0, alpha = 0.88) +
  scale_colour_manual(values = phi_palette(length(unique(pca_groups)), "Prism")) +
  labs(
    title = sprintf("PCA Score Plot (%s scaling)", scale_mode),
    x = sprintf("PC1 (%.1f%%)", var_exp[[1L]] * 100),
    y = sprintf("PC2 (%.1f%%)", if (length(var_exp) >= 2L) var_exp[[2L]] * 100 else 0),
    colour = opts$group_col
  ) +
  theme_phi(base_size = 11)
if (all(table(pca_groups) >= 4L)) {
  p_pca <- p_pca + stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.6, show.legend = FALSE)
}
save_ggplot(p_pca, pca_plot_path, width = 7.0, height = 5.4)

artifacts$pca_scores <- write_artifact(pca_scores_path, tool = "mb_multivariate", title = "PCA sample scores", inputs = opts$input)
artifacts$pca_loadings <- write_artifact(pca_load_path, tool = "mb_multivariate", title = "PCA feature loadings", inputs = opts$input)
artifacts$pca_plot <- write_artifact(pca_plot_path, tool = "mb_multivariate", title = "PCA score plot", inputs = opts$input)

res$pca <- list(
  n_samples = length(pca_samples),
  n_features = ncol(X_pca),
  variance_explained = round(var_exp[seq_len(n_pc)], 4)
)

# --- 2. Supervised PLS-DA & OPLS-DA (biological samples only) ---------------
method <- tolower(opts$method)
if (!(method %in% c("auto", "pca", "plsda", "oplsda", "both"))) {
  fail(sprintf("Unsupported --method '%s' (use auto, pca, plsda, oplsda, or both)", opts$method))
}

if (method != "pca") {
  bio_samples <- qc_info$bio
  bio_groups <- as.character(mdf[[opts$group_col]][match(bio_samples, mdf[[scol]])])
  uniq_bio <- unique(bio_groups[!is.na(bio_groups) & nzchar(trimws(bio_groups))])
  if (length(uniq_bio) < 2L) {
    fail(sprintf("Supervised modeling requires >= 2 biological groups, found %d.", length(uniq_bio)))
  }
  if (!requireNamespace("ropls", quietly = TRUE)) {
    fail("Bioconductor package 'ropls' is required for PLS-DA / OPLS-DA.",
         fix = "Run inside plugin:metabolomics R environment.")
  }

  X_bio_raw <- t(mat[, bio_samples, drop = FALSE])
  v_bio <- apply(X_bio_raw, 2L, stats::var)
  keep_vb <- is.finite(v_bio) & v_bio > 0
  X_bio <- X_bio_raw[, keep_vb, drop = FALSE]
  y_bio <- factor(bio_groups, levels = uniq_bio)
  ropls_scale <- if (scale_mode == "uv") "standard" else scale_mode
  cv_folds <- min(7L, nrow(X_bio))
  run_plsda <- method %in% c("auto", "plsda", "both")
  run_oplsda <- (method %in% c("oplsda", "both") || (method == "auto" && length(uniq_bio) == 2L))

  if (method == "oplsda" && length(uniq_bio) != 2L) {
    fail(sprintf("OPLS-DA requires exactly 2 biological groups, found %d (%s).",
                 length(uniq_bio), paste(uniq_bio, collapse = ", ")))
  }

  # 2a. PLS-DA
  if (run_plsda) {
    set.seed(as.integer(opts$seed))
    pred_i <- max(1L, min(as.integer(opts$n_comp), nrow(X_bio) - 2L, ncol(X_bio) - 1L))
    pls_fit <- tryCatch(
      suppressWarnings(ropls::opls(
        X_bio, y_bio,
        predI = pred_i, orthoI = 0L,
        scaleC = ropls_scale, crossvalI = cv_folds,
        permI = as.integer(opts$n_perm),
        fig.pdfC = "none", info.txtC = "none"
      )),
      error = function(e) fail(paste("ropls PLS-DA failed:", conditionMessage(e)))
    )
    sc_mn <- as.data.frame(ropls::getScoreMN(pls_fit))
    vip_v <- ropls::getVipVn(pls_fit)
    sum_df <- ropls::getSummaryDF(pls_fit)

    pls_scores_df <- cbind(
      data.frame(sample_id = bio_samples, group = bio_groups, stringsAsFactors = FALSE),
      sc_mn
    )
    vip_df <- data.frame(
      feature_id = names(vip_v),
      vip = as.numeric(vip_v),
      stringsAsFactors = FALSE
    )
    vip_df <- vip_df[order(-vip_df$vip), , drop = FALSE]
    rownames(vip_df) <- NULL

    pls_scores_path <- file.path(opts$output_dir, "plsda_scores.tsv")
    pls_vip_path <- file.path(opts$output_dir, "plsda_vip.tsv")
    pls_plot_path <- file.path(opts$output_dir, "plsda_scores.png")
    write_tsv_utf8(pls_scores_df, pls_scores_path)
    write_tsv_utf8(vip_df, pls_vip_path)

    if (ncol(sc_mn) >= 2L) {
      xcol <- colnames(sc_mn)[[1L]]
      ycol <- colnames(sc_mn)[[2L]]
      p_pls <- ggplot(pls_scores_df, aes(x = .data[[xcol]], y = .data[[ycol]], colour = group)) +
        geom_point(size = 3.0, alpha = 0.88) +
        scale_colour_manual(values = phi_palette(length(uniq_bio), "Prism")) +
        labs(
          title = "PLS-DA Score Plot",
          subtitle = sprintf("R2Y=%.3f | Q2=%.3f | perm pQ2=%s",
                             as.numeric(sum_df[["R2Y(cum)"]][[1L]]),
                             as.numeric(sum_df[["Q2(cum)"]][[1L]]),
                             as.character(sum_df[["pQ2"]][[1L]] %||% "NA")),
          x = xcol, y = ycol, colour = opts$group_col
        ) +
        theme_phi(base_size = 11)
      save_ggplot(p_pls, pls_plot_path, width = 7.0, height = 5.4)
      artifacts$plsda_plot <- write_artifact(pls_plot_path, tool = "mb_multivariate", title = "PLS-DA score plot", inputs = opts$input)
    }

    artifacts$plsda_scores <- write_artifact(pls_scores_path, tool = "mb_multivariate", title = "PLS-DA scores", inputs = opts$input)
    artifacts$plsda_vip <- write_artifact(pls_vip_path, tool = "mb_multivariate", title = "PLS-DA VIP scores", inputs = opts$input)

    res$plsda <- list(
      n_samples = length(bio_samples),
      n_components = as.integer(ncol(sc_mn)),
      r2x_cum = round(as.numeric(sum_df[["R2X(cum)"]][[1L]]), 4),
      r2y_cum = round(as.numeric(sum_df[["R2Y(cum)"]][[1L]]), 4),
      q2_cum = round(as.numeric(sum_df[["Q2(cum)"]][[1L]]), 4),
      perm_p_r2y = if ("pR2Y" %in% colnames(sum_df)) round(as.numeric(sum_df[["pR2Y"]][[1L]]), 4) else NULL,
      perm_p_q2 = if ("pQ2" %in% colnames(sum_df)) round(as.numeric(sum_df[["pQ2"]][[1L]]), 4) else NULL,
      n_vip_gt1 = as.integer(sum(vip_df$vip > 1.0, na.rm = TRUE))
    )
  }

  # 2b. Binary OPLS-DA + S-plot
  if (run_oplsda && length(uniq_bio) == 2L) {
    set.seed(as.integer(opts$seed))
    ortho_i <- max(1L, as.integer(opts$n_ortho))
    opls_fit <- tryCatch(
      suppressWarnings(ropls::opls(
        X_bio, y_bio,
        predI = 1L, orthoI = ortho_i,
        scaleC = ropls_scale, crossvalI = cv_folds,
        permI = as.integer(opts$n_perm),
        fig.pdfC = "none", info.txtC = "none"
      )),
      error = function(e) {
        info("WARNING: OPLS-DA failed (", conditionMessage(e), ").")
        NULL
      }
    )
    if (!is.null(opls_fit)) {
      sc_p <- ropls::getScoreMN(opls_fit)
      sc_o <- ropls::getScoreMN(opls_fit, orthoL = TRUE)
      if (is.null(sc_p) || ncol(sc_p) < 1L || is.null(sc_o) || ncol(sc_o) < 1L) {
        info("WARNING: OPLS-DA returned no valid predictive/orthogonal scores; skipping OPLS-DA outputs.")
        opls_fit <- NULL
      }
    }
    if (!is.null(opls_fit)) {
      t_pred <- as.numeric(sc_p[, 1L])
      t_orth <- as.numeric(sc_o[, 1L])
      vip_pred <- ropls::getVipVn(opls_fit)
      sum_o <- ropls::getSummaryDF(opls_fit)

      # S-plot coordinates: p_cov = cov(X_scaled, t_pred) / var(t_pred), p_corr = cor(X_scaled, t_pred)
      X_sc <- scale_matrix(X_bio, scale_mode)
      t_var <- stats::var(t_pred)
      p_cov <- if (is.finite(t_var) && t_var > 0) as.numeric(stats::cov(X_sc, t_pred)) / t_var else rep(0, ncol(X_sc))
      p_corr <- suppressWarnings(as.numeric(stats::cor(X_sc, t_pred)))
      p_corr[!is.finite(p_corr)] <- 0

      opls_scores_df <- data.frame(
        sample_id = bio_samples,
        group = bio_groups,
        t_pred = t_pred,
        t_orth = t_orth,
        stringsAsFactors = FALSE
      )
      splot_df <- data.frame(
        feature_id = colnames(X_bio),
        p_cov = round(p_cov, 6),
        p_corr = round(p_corr, 5),
        vip_pred = round(as.numeric(vip_pred[colnames(X_bio)]), 5),
        stringsAsFactors = FALSE
      )
      splot_df <- splot_df[order(-splot_df$vip_pred), , drop = FALSE]
      rownames(splot_df) <- NULL

      os_path <- file.path(opts$output_dir, "oplsda_scores.tsv")
      sp_path <- file.path(opts$output_dir, "oplsda_splot.tsv")
      osp_plot <- file.path(opts$output_dir, "oplsda_scores.png")
      spl_plot <- file.path(opts$output_dir, "oplsda_splot.png")
      write_tsv_utf8(opls_scores_df, os_path)
      write_tsv_utf8(splot_df, sp_path)

      p_os <- ggplot(opls_scores_df, aes(x = t_pred, y = t_orth, colour = group)) +
        geom_point(size = 3.0, alpha = 0.88) +
        scale_colour_manual(values = phi_palette(2L, "Prism")) +
        labs(
          title = "OPLS-DA Score Plot",
          subtitle = sprintf("R2Y=%.3f | Q2=%.3f | perm pQ2=%s",
                             as.numeric(sum_o[["R2Y(cum)"]][[1L]]),
                             as.numeric(sum_o[["Q2(cum)"]][[1L]]),
                             as.character(sum_o[["pQ2"]][[1L]] %||% "NA")),
          x = "Predictive Component (t1)", y = "Orthogonal Component (to1)", colour = opts$group_col
        ) +
        theme_phi(base_size = 11)
      save_ggplot(p_os, osp_plot, width = 7.0, height = 5.4)

      splot_df$highlight <- ifelse(splot_df$vip_pred > 1.0 & abs(splot_df$p_corr) >= 0.5, "VIP>1 & |p(corr)|>=0.5", "Other")
      p_sp <- ggplot(splot_df, aes(x = p_cov, y = p_corr, colour = highlight)) +
        geom_point(alpha = 0.75, size = 1.8) +
        geom_hline(yintercept = c(-0.5, 0.5), linetype = "dotted", colour = "#64748b") +
        scale_colour_manual(values = c("VIP>1 & |p(corr)|>=0.5" = "#cc503e", "Other" = "#94a3b8")) +
        labs(
          title = "OPLS-DA S-Plot",
          x = "Modelled Covariance p(1)", y = "Modelled Correlation p(corr)(1)", colour = "Putative Marker"
        ) +
        theme_phi(base_size = 11)
      save_ggplot(p_sp, spl_plot, width = 7.0, height = 5.4)

      artifacts$oplsda_scores <- write_artifact(os_path, tool = "mb_multivariate", title = "OPLS-DA scores", inputs = opts$input)
      artifacts$oplsda_splot <- write_artifact(sp_path, tool = "mb_multivariate", title = "OPLS-DA S-plot table", inputs = opts$input)
      artifacts$oplsda_scores_plot <- write_artifact(osp_plot, tool = "mb_multivariate", title = "OPLS-DA score plot", inputs = opts$input)
      artifacts$oplsda_splot_plot <- write_artifact(spl_plot, tool = "mb_multivariate", title = "OPLS-DA S-plot", inputs = opts$input)

      res$oplsda <- list(
        n_samples = length(bio_samples),
        n_ortho = as.integer(ortho_i),
        r2x_cum = round(as.numeric(sum_o[["R2X(cum)"]][[1L]]), 4),
        r2y_cum = round(as.numeric(sum_o[["R2Y(cum)"]][[1L]]), 4),
        q2_cum = round(as.numeric(sum_o[["Q2(cum)"]][[1L]]), 4),
        perm_p_r2y = if ("pR2Y" %in% colnames(sum_o)) round(as.numeric(sum_o[["pR2Y"]][[1L]]), 4) else NULL,
        perm_p_q2 = if ("pQ2" %in% colnames(sum_o)) round(as.numeric(sum_o[["pQ2"]][[1L]]), 4) else NULL,
        n_vip_gt1 = as.integer(sum(splot_df$vip_pred > 1.0, na.rm = TRUE))
      )
    }
  }
}

res$artifacts <- artifacts
emit(res)
