#!/usr/bin/env Rscript
# Longitudinal Bulk RNA-seq Natural Cubic Spline Time-Course & Trajectory Clustering
#
# Tests dynamic temporal expression (single-series: ~ ns(time, df)) or differential
# temporal trajectories between experimental groups (multi-series: ~ group * ns(time, df))
# using edgeR quasi-likelihood omnibus F-tests (for raw counts) or limma empirical-Bayes
# moderated F-tests (for log-normalized expression), followed by Z-scored k-means
# temporal module clustering.
#
# Methodological references:
#   - Law, C. W. et al. RNA-seq analysis is easy as 1-2-3 with limma, Glimma and edgeR.
#     F1000Research 5, 1408 (2016). (Natural cubic spline time-course with edgeR QLF)
#   - Conesa, A. et al. maSigPro: a method to identify significantly differential
#     expression profiles in time-course microarray experiments.
#     Bioinformatics 22, 1096-1102 (2006). (Group x time interaction & trajectory clustering)
#   - Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for
#     differential expression analysis of digital gene expression data.
#     Bioinformatics 26, 139-140 (2010).

suppressPackageStartupMessages({
  library(splines)
  library(ggplot2)
})

# Locate and source shared bulk-rna-seq helper library
.locate_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sdir <- if (length(file_arg) > 0L) normalizePath(dirname(file_arg[[1L]]), winslash = "/", mustWork = FALSE) else getwd()
  cand <- file.path(dirname(dirname(dirname(sdir))), "lib", "_common.R")
  if (file.exists(cand)) return(cand)
  stop(paste("Cannot find _common.R at:", cand))
}
source(.locate_common(), local = FALSE)

opt_specs <- list(
  list(flag = "--counts", dest = "counts", type = "character", default = NULL, required = FALSE, help = "Expression/count matrix TSV/CSV (alias of --input)"),
  list(flag = "--input", dest = "input", type = "character", default = NULL, required = FALSE, help = "Expression/count matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, required = TRUE, help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, required = FALSE, help = "Sample ID column in metadata"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = "time", required = FALSE, help = "Numeric timepoint column in metadata (default time)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL, required = FALSE, help = "Optional group column for differential trajectory interaction test"),
  list(flag = "--reference_group", dest = "reference_group", type = "character", default = NULL, required = FALSE, help = "Optional reference level in group_col"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL, required = FALSE, help = "Optional comma-separated covariates"),
  list(flag = "--spline_df", dest = "spline_df", type = "integer", default = 3L, required = FALSE, help = "Natural cubic spline degrees of freedom (default 3)"),
  list(flag = "--n_clusters", dest = "n_clusters", type = "integer", default = 4L, required = FALSE, help = "Number of k-means temporal trajectory clusters (default 4)"),
  list(flag = "--min_count", dest = "min_count", type = "integer", default = 10L, required = FALSE, help = "Minimum total count across samples for raw counts (default 10)"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05, required = FALSE, help = "BH FDR threshold for significant trajectories (default 0.05)"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L, required = FALSE, help = "Random seed for clustering reproducibility (default 42)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = NULL, required = TRUE, help = "Output directory")
)

args <- parse_cli_args(opt_specs, description = "Longitudinal Bulk RNA-seq Spline Time-Course Analysis")

in_path <- args$input %||% args$counts
if (is.null(in_path) || !nzchar(in_path)) {
  fail("Provide an expression/count matrix via --input or --counts")
}
if (args$spline_df < 1L) fail("--spline_df must be >= 1")
if (args$n_clusters < 1L) fail("--n_clusters must be >= 1")
if (args$fdr <= 0 || args$fdr >= 1) fail("--fdr must be in (0, 1)")

dir.create(args$output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Read expression matrix and metadata
mat <- read_expression_matrix(in_path)
meta_res <- read_metadata_table(args$metadata, sample_col = args$sample_col)
meta <- meta_res$df
scol <- meta_res$sample_col

if (!(args$time_col %in% colnames(meta))) {
  fail(sprintf("time_col '%s' not found in metadata columns: %s", args$time_col, paste(colnames(meta), collapse = ", ")))
}

common_samples <- intersect(colnames(mat), meta[[scol]])
if (length(common_samples) < 4L) {
  fail(sprintf("Fewer than 4 overlapping samples between matrix (%d) and metadata (%d)", ncol(mat), nrow(meta)))
}
matched_meta_rows <- meta[[scol]] %in% common_samples
if (any(duplicated(meta[[scol]][matched_meta_rows]))) {
  dups <- unique(meta[[scol]][matched_meta_rows][duplicated(meta[[scol]][matched_meta_rows])])
  fail(sprintf("Duplicate sample ID(s) found in metadata '%s': %s", scol, paste(dups, collapse = ", ")))
}
mat <- mat[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta[[scol]]), , drop = FALSE]
rownames(meta) <- common_samples

time_vec <- suppressWarnings(as.numeric(meta[[args$time_col]]))
if (any(!is.finite(time_vec))) {
  fail(sprintf("time_col '%s' contains non-numeric or NA values", args$time_col))
}
unique_times <- sort(unique(time_vec))
n_timepoints <- length(unique_times)
if (n_timepoints < 2L) {
  fail("Time-course analysis requires at least 2 distinct timepoints")
}

warnings_list <- character(0)
df_eff <- min(as.integer(args$spline_df), n_timepoints - 1L)
if (df_eff < args$spline_df) {
  warnings_list <- c(warnings_list, sprintf("Capped spline_df from %d to %d (= n_timepoints - 1).", args$spline_df, df_eff))
}

# Check group mode
has_group <- !is.null(args$group_col) && nzchar(args$group_col)
if (has_group) {
  if (!(args$group_col %in% colnames(meta))) {
    fail(sprintf("group_col '%s' not found in metadata columns: %s", args$group_col, paste(colnames(meta), collapse = ", ")))
  }
  grp_raw <- trimws(as.character(meta[[args$group_col]]))
  if (any(is.na(grp_raw) | !nzchar(grp_raw))) {
    fail(sprintf("group_col '%s' contains missing values", args$group_col))
  }
  grp_levels <- unique(grp_raw)
  if (length(grp_levels) < 2L) {
    warnings_list <- c(warnings_list, sprintf("group_col '%s' has only 1 level; falling back to single-series dynamic trajectory test.", args$group_col))
    has_group <- FALSE
  } else {
    if (!is.null(args$reference_group) && nzchar(args$reference_group)) {
      if (!(args$reference_group %in% grp_levels)) {
        fail(sprintf("reference_group '%s' not found in group_col '%s' levels: %s",
                     args$reference_group, args$group_col, paste(grp_levels, collapse = ", ")))
      }
      grp_levels <- c(args$reference_group, setdiff(grp_levels, args$reference_group))
    }
    meta$.phi_group <- factor(grp_raw, levels = grp_levels)
  }
}

# Covariates
cov_cols <- split_csv_arg(args$covariates)
if (length(cov_cols) > 0L) {
  miss_cov <- setdiff(cov_cols, colnames(meta))
  if (length(miss_cov) > 0L) {
    fail(sprintf("Covariate column(s) not found in metadata: %s", paste(miss_cov, collapse = ", ")))
  }
}

# 2. Construct natural cubic spline basis (knots from unique_times to prevent duplicate knots on unbalanced designs)
if (df_eff > 1L) {
  internal_knots <- stats::quantile(unique_times, probs = seq_len(df_eff - 1L) / df_eff, names = FALSE)
  spline_mat <- splines::ns(time_vec, knots = internal_knots, Boundary.knots = range(unique_times))
} else {
  spline_mat <- splines::ns(time_vec, df = 1L, Boundary.knots = range(unique_times))
}
spline_basis <- as.data.frame(spline_mat)
spline_names <- paste0("phi_sp", seq_len(ncol(spline_basis)))
colnames(spline_basis) <- spline_names

design_df <- cbind(meta, spline_basis)
sp_rhs <- paste(spline_names, collapse = " + ")
cov_rhs <- if (length(cov_cols) > 0L) paste(paste0("`", cov_cols, "`"), collapse = " + ") else NULL

if (has_group) {
  inter_terms <- paste(paste0(".phi_group:", spline_names), collapse = " + ")
  rhs <- paste(c(cov_rhs, ".phi_group", sp_rhs, inter_terms), collapse = " + ")
  analysis_mode <- "multi_group_interaction"
} else {
  rhs <- paste(c(cov_rhs, sp_rhs), collapse = " + ")
  analysis_mode <- "single_series_dynamic"
}

design <- stats::model.matrix(stats::as.formula(paste("~", rhs)), data = design_df)
if (nrow(design) <= ncol(design)) {
  fail(sprintf("Insufficient residual degrees of freedom: %d samples for %d design parameters (reduce --spline_df or covariates).",
               nrow(design), ncol(design)))
}
if (qr(design)$rank < ncol(design)) {
  fail(sprintf("Design matrix is rank-deficient (rank %d < %d columns); check for collinearity between covariates, group, and timepoints.",
               qr(design)$rank, ncol(design)))
}

if (has_group) {
  test_coef <- grep(":phi_sp[0-9]+$", colnames(design))
} else {
  test_coef <- grep("^phi_sp[0-9]+$", colnames(design))
}
if (length(test_coef) == 0L) {
  fail("Internal error: could not locate spline coefficients in design matrix.")
}

# 3. Scale-aware statistical engine (edgeR QLF for raw counts, limma eBayes for normalized)
value_kind <- infer_value_kind(mat)
if (identical(value_kind, "raw_counts")) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    fail("edgeR package is required for raw count time-course modeling.")
  }
  keep_genes <- rowSums(mat, na.rm = TRUE) >= args$min_count & rowSums(mat > 0, na.rm = TRUE) >= 2L
  if (sum(keep_genes) < 5L) {
    fail(sprintf("Too few expressed genes (%d) passed --min_count %d", sum(keep_genes), args$min_count))
  }
  mat_filt <- mat[keep_genes, , drop = FALSE]
  dge <- edgeR::DGEList(counts = mat_filt)
  dge <- edgeR::calcNormFactors(dge, method = "TMM")
  dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = test_coef)
  tab <- qlf$table
  res_df <- data.frame(
    gene = rownames(tab),
    ave_logcpm = as.numeric(tab$logCPM),
    f_stat = as.numeric(tab$F),
    pvalue = as.numeric(tab$PValue),
    stringsAsFactors = FALSE
  )
  log_expr <- edgeR::cpm(dge, log = TRUE, prior.count = 1)
  engine_used <- "edgeR_QLF_spline"
} else {
  if (!requireNamespace("limma", quietly = TRUE)) {
    fail("limma package is required for normalized expression time-course modeling.")
  }
  log_expr <- to_log2_cpm(mat, value_kind = value_kind)
  keep_genes <- apply(log_expr, 1L, function(x) stats::sd(x, na.rm = TRUE) > 1e-8)
  if (sum(keep_genes) < 5L) {
    fail("Too few variable genes for limma time-course modeling.")
  }
  log_expr <- log_expr[keep_genes, , drop = FALSE]
  fit <- limma::lmFit(log_expr, design)
  fit <- limma::eBayes(fit, robust = TRUE)
  tt <- limma::topTable(fit, coef = test_coef, number = Inf, sort.by = "none")
  f_col <- if ("F" %in% colnames(tt)) as.numeric(tt$F) else as.numeric(tt$t)^2
  res_df <- data.frame(
    gene = rownames(tt),
    ave_logcpm = as.numeric(tt$AveExpr),
    f_stat = f_col,
    pvalue = as.numeric(tt$P.Value),
    stringsAsFactors = FALSE
  )
  engine_used <- "limma_eBayes_spline"
}

res_df$fdr <- bh_fdr(res_df$pvalue)
res_df$significant <- res_df$fdr <= args$fdr

# 4. Compute temporal amplitude & peak time per gene
n_g <- nrow(log_expr)
max_delta <- numeric(n_g)
peak_time <- numeric(n_g)

if (has_group) {
  lvls <- levels(meta$.phi_group)
  ref_lvl <- lvls[[1L]]
  alt_lvls <- lvls[-1L]
  # Compute per-(group, time) means
  gt_means <- list()
  for (lv in lvls) {
    m_lv <- matrix(NA_real_, nrow = n_g, ncol = n_timepoints)
    for (ti in seq_len(n_timepoints)) {
      idx_s <- which(meta$.phi_group == lv & time_vec == unique_times[[ti]])
      if (length(idx_s) > 0L) {
        m_lv[, ti] <- rowMeans(log_expr[, idx_s, drop = FALSE], na.rm = TRUE)
      }
    }
    gt_means[[lv]] <- m_lv
  }
  # Max absolute divergence between non-reference and reference group across timepoints
  diff_mat <- abs(gt_means[[alt_lvls[[1L]]]] - gt_means[[ref_lvl]])
  if (length(alt_lvls) > 1L) {
    for (al in alt_lvls[-1L]) {
      diff_mat <- pmax(diff_mat, abs(gt_means[[al]] - gt_means[[ref_lvl]]), na.rm = TRUE)
    }
  }
  for (gi in seq_len(n_g)) {
    row_d <- diff_mat[gi, ]
    if (all(!is.finite(row_d))) {
      max_delta[[gi]] <- NA_real_
      peak_time[[gi]] <- NA_real_
    } else {
      mi <- which.max(row_d)
      max_delta[[gi]] <- row_d[[mi]]
      peak_time[[gi]] <- unique_times[[mi]]
    }
  }
} else {
  t_means <- matrix(NA_real_, nrow = n_g, ncol = n_timepoints)
  for (ti in seq_len(n_timepoints)) {
    idx_s <- which(time_vec == unique_times[[ti]])
    if (length(idx_s) > 0L) {
      t_means[, ti] <- rowMeans(log_expr[, idx_s, drop = FALSE], na.rm = TRUE)
    }
  }
  for (gi in seq_len(n_g)) {
    row_m <- t_means[gi, ]
    if (all(!is.finite(row_m))) {
      max_delta[[gi]] <- NA_real_
      peak_time[[gi]] <- NA_real_
    } else {
      max_delta[[gi]] <- max(row_m, na.rm = TRUE) - min(row_m, na.rm = TRUE)
      peak_time[[gi]] <- unique_times[[which.max(row_m)]]
    }
  }
}

res_df$max_delta_log2 <- max_delta
res_df$peak_time <- peak_time
res_df$cluster <- NA_integer_

# 5. Temporal module clustering (Z-scored k-means on significant genes)
sig_genes <- res_df$gene[res_df$significant]
cluster_summary_df <- data.frame(
  cluster = integer(0),
  n_genes = integer(0),
  peak_time_median = numeric(0),
  mean_f_stat = numeric(0),
  stringsAsFactors = FALSE
)
plot_df <- data.frame()

if (length(sig_genes) >= 1L) {
  # Build profile matrix across ordered (group, time) cells
  if (has_group) {
    lvls <- levels(meta$.phi_group)
    prof_cols <- list()
    col_meta <- list()
    for (lv in lvls) {
      for (tval in unique_times) {
        idx_s <- which(meta$.phi_group == lv & time_vec == tval)
        if (length(idx_s) > 0L) {
          cname <- paste0(lv, "__t", tval)
          prof_cols[[cname]] <- rowMeans(log_expr[sig_genes, idx_s, drop = FALSE], na.rm = TRUE)
          col_meta[[cname]] <- list(group = lv, time = tval)
        }
      }
    }
    prof_mat <- do.call(cbind, prof_cols)
  } else {
    prof_cols <- list()
    col_meta <- list()
    for (tval in unique_times) {
      idx_s <- which(time_vec == tval)
      if (length(idx_s) > 0L) {
        cname <- paste0("All__t", tval)
        prof_cols[[cname]] <- rowMeans(log_expr[sig_genes, idx_s, drop = FALSE], na.rm = TRUE)
        col_meta[[cname]] <- list(group = "All", time = tval)
      }
    }
    prof_mat <- do.call(cbind, prof_cols)
  }
  rownames(prof_mat) <- sig_genes

  # Row-wise Z-score (preserve matrix shape even for 1 gene)
  z_mat <- t(scale(t(prof_mat)))
  if (!is.matrix(z_mat)) {
    z_mat <- matrix(z_mat, nrow = length(sig_genes), dimnames = list(sig_genes, colnames(prof_mat)))
  }
  rownames(z_mat) <- sig_genes
  colnames(z_mat) <- colnames(prof_mat)
  z_mat[!is.finite(z_mat)] <- 0

  n_unique_rows <- nrow(unique(round(z_mat, 6)))
  k_eff <- min(as.integer(args$n_clusters), length(sig_genes), n_unique_rows)
  if (k_eff >= 2L) {
    set.seed(args$seed)
    km <- stats::kmeans(z_mat, centers = k_eff, nstart = 25L, iter.max = 100L)
    cl_raw <- km$cluster
  } else {
    cl_raw <- rep(1L, length(sig_genes))
  }

  # Re-index clusters by descending cluster size for deterministic labeling
  cl_sizes <- sort(table(cl_raw), decreasing = TRUE)
  cl_map <- stats::setNames(seq_along(cl_sizes), names(cl_sizes))
  cl_final <- as.integer(cl_map[as.character(cl_raw)])
  names(cl_final) <- sig_genes

  res_df$cluster[match(sig_genes, res_df$gene)] <- cl_final

  # Cluster summary table
  cl_ids <- sort(unique(cl_final))
  cluster_summary_df <- do.call(rbind, lapply(cl_ids, function(cid) {
    gs <- sig_genes[cl_final == cid]
    sub_r <- res_df[res_df$gene %in% gs, , drop = FALSE]
    data.frame(
      cluster = as.integer(cid),
      n_genes = length(gs),
      peak_time_median = stats::median(sub_r$peak_time, na.rm = TRUE),
      mean_f_stat = mean(sub_r$f_stat, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))

  # Build long plotting dataframe (cap individual faint lines at 80 genes/cluster for readability)
  plot_rows <- list()
  for (cid in cl_ids) {
    gs <- sig_genes[cl_final == cid]
    cl_label <- sprintf("Cluster %d (n=%d)", cid, length(gs))
    gs_draw <- if (length(gs) > 80L) gs[seq_len(80L)] else gs
    for (cname in colnames(z_mat)) {
      cm <- col_meta[[cname]]
      plot_rows[[length(plot_rows) + 1L]] <- data.frame(
        gene = gs_draw,
        cluster_label = cl_label,
        group = cm$group,
        time = cm$time,
        z_expr = as.numeric(z_mat[gs_draw, cname]),
        stringsAsFactors = FALSE
      )
    }
  }
  plot_df <- do.call(rbind, plot_rows)
  plot_df$cluster_label <- factor(
    plot_df$cluster_label,
    levels = sprintf("Cluster %d (n=%d)", cluster_summary_df$cluster, cluster_summary_df$n_genes)
  )
}

# Sort results by FDR then descending F-stat
res_df <- res_df[order(res_df$fdr, -res_df$f_stat), , drop = FALSE]
rownames(res_df) <- NULL
sig_df <- res_df[res_df$significant, , drop = FALSE]
rownames(sig_df) <- NULL

# 6. Write outputs
res_tsv <- file.path(args$output_dir, "timecourse_results.tsv")
sig_tsv <- file.path(args$output_dir, "timecourse_significant.tsv")
cl_tsv <- file.path(args$output_dir, "timecourse_clusters.tsv")
fig_png <- file.path(args$output_dir, "timecourse_trajectories.png")

write_tsv_utf8(res_df, res_tsv)
write_tsv_utf8(sig_df, sig_tsv)
write_tsv_utf8(cluster_summary_df, cl_tsv)

# 7. Trajectory plot
if (nrow(plot_df) > 0L) {
  mean_df <- stats::aggregate(z_expr ~ cluster_label + group + time, data = plot_df, FUN = mean)
  n_grp_plot <- length(unique(plot_df$group))
  pal <- phi_palette(max(2L, n_grp_plot), name = "Prism")

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = time, y = z_expr, colour = group)) +
    ggplot2::geom_line(
      ggplot2::aes(group = interaction(gene, group)),
      alpha = 0.18,
      linewidth = 0.45
    ) +
    ggplot2::geom_line(
      data = mean_df,
      ggplot2::aes(group = group),
      linewidth = 1.35
    ) +
    ggplot2::geom_point(
      data = mean_df,
      size = 2.4
    ) +
    ggplot2::facet_wrap(~ cluster_label, scales = "free_y") +
    ggplot2::scale_colour_manual(values = pal) +
    ggplot2::labs(
      title = if (has_group) "Differential Temporal Gene Trajectories (Group x Spline)" else "Dynamic Temporal Gene Trajectories (Spline)",
      subtitle = sprintf("Engine: %s | df=%d | Significant genes: %d (FDR <= %g)", engine_used, df_eff, nrow(sig_df), args$fdr),
      x = sprintf("Time (%s)", args$time_col),
      y = "Z-scored Mean Expression (log2)",
      colour = if (has_group) args$group_col else "Series"
    ) +
    theme_phi(base_size = 10.5, border = TRUE)

  if (!has_group) {
    p <- p + ggplot2::theme(legend.position = "none")
  }
} else {
  p <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = sprintf("No significant temporal genes at FDR <= %g", args$fdr), size = 4.5) +
    ggplot2::theme_void()
}
save_ggplot(p, fig_png, width = 9.0, height = 5.6, dpi = 220)

params_rec <- list(
  time_col = args$time_col,
  group_col = args$group_col,
  reference_group = args$reference_group,
  covariates = cov_cols,
  spline_df_effective = df_eff,
  n_clusters_requested = args$n_clusters,
  fdr = args$fdr,
  engine = engine_used,
  analysis_mode = analysis_mode
)
in_paths <- c(in_path, args$metadata)

write_artifact(res_tsv, tool = "rna:timecourse", title = "Longitudinal RNA-seq Spline Time-Course Results", inputs = in_paths, parameters = params_rec, shape = dim(res_df))
write_artifact(sig_tsv, tool = "rna:timecourse", title = "Significant Longitudinal RNA-seq Genes", inputs = in_paths, parameters = params_rec, shape = dim(sig_df))
write_artifact(cl_tsv, tool = "rna:timecourse", title = "Temporal Expression Cluster Summary", inputs = in_paths, parameters = params_rec, shape = dim(cluster_summary_df))
write_artifact(fig_png, tool = "rna:timecourse", title = "Longitudinal Gene Trajectory Clusters", inputs = in_paths, parameters = params_rec)

top_n <- min(10L, nrow(res_df))
top_genes <- if (top_n > 0L) res_df[seq_len(top_n), c("gene", "f_stat", "pvalue", "fdr", "max_delta_log2", "peak_time", "cluster"), drop = FALSE] else res_df

emit(list(
  method = "Natural Cubic Spline Time-Course (Law F1000Research 2016 / Conesa Bioinformatics 2006)",
  engine = engine_used,
  analysis_mode = analysis_mode,
  value_kind = value_kind,
  n_samples = length(common_samples),
  n_timepoints = n_timepoints,
  timepoints = as.list(unique_times),
  spline_df_effective = df_eff,
  n_genes_tested = nrow(res_df),
  n_significant = nrow(sig_df),
  n_clusters_found = nrow(cluster_summary_df),
  fdr_threshold = args$fdr,
  warnings = as.list(warnings_list),
  clusters = cluster_summary_df,
  top_genes = top_genes,
  outputs = list(
    timecourse_results = res_tsv,
    timecourse_significant = sig_tsv,
    timecourse_clusters = cl_tsv,
    trajectories_plot = fig_png
  )
))
