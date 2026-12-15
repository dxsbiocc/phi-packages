#!/usr/bin/env Rscript
# meth_deconv.R — Reference-based DNA Methylation Cell-Type Deconvolution.
# Implements:
#   - RPC (Robust Partial Correlations via Huber M-estimation, Teschendorff et al. 2017)
#   - CP  (Constrained Projection QP via quadprog::solve.QP, Houseman et al. 2012)
#   - CBS (EpiDISH/CIBERSORT nu-SVR when EpiDISH is installed)
# Supports user-supplied reference centroid matrices (--ref_matrix) OR built-in
# EpiDISH reference panels (--ref_panel blood | blood_12 | epi_fib_ic | breast).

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
  list(flag = "--ref_matrix", dest = "ref_matrix", type = "character", default = NULL),
  list(flag = "--ref_panel", dest = "ref_panel", type = "character", default = "blood"),
  list(flag = "--method", dest = "method", type = "character", default = "RPC"),
  list(flag = "--sum_to_one", dest = "sum_to_one", type = "logical", default = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--min_overlap", dest = "min_overlap", type = "integer", default = 10L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Reference-based DNA methylation cell-type deconvolution (RPC / Houseman CP / CBS)")

method <- toupper(trimws(opts$method))
if (!(method %in% c("RPC", "CP", "CBS"))) {
  fail(paste0("Unsupported --method '", opts$method, "'. Choose RPC, CP, or CBS."))
}
if (method == "RPC") require_pkg("MASS")
if (method == "CP") require_pkg("quadprog")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load bulk methylation matrix and convert to beta-value scale [0, 1]
mm <- read_meth_matrix(opts$matrix)
beta_mat <- if (mm$scale == "m_value") m_to_beta(mm$mat) else mm$mat
beta_mat <- pmin(pmax(beta_mat, 0), 1)

# 2. Load reference centroid matrix
ref_source <- NULL
if (!is.null(opts$ref_matrix) && nzchar(opts$ref_matrix)) {
  rm <- read_meth_matrix(opts$ref_matrix)
  ref_mat <- if (rm$scale == "m_value") m_to_beta(rm$mat) else rm$mat
  ref_mat <- pmin(pmax(ref_mat, 0), 1)
  ref_source <- normalizePath(opts$ref_matrix, mustWork = FALSE)
} else {
  if (!requireNamespace("EpiDISH", quietly = TRUE)) {
    fail("No --ref_matrix supplied and Bioconductor package 'EpiDISH' is not installed. Supply --ref_matrix (CpG x cell_type beta centroids) or install EpiDISH.")
  }
  panel_map <- c(
    blood = "centDHSbloodDMC.m",
    blood_12 = "cent12CT.m",
    epi_fib_ic = "centEpiFibIC.m",
    breast = "centEpiFibFatIC.m"
  )
  p_key <- tolower(trimws(opts$ref_panel))
  if (!(p_key %in% names(panel_map))) {
    fail(paste0("Unknown --ref_panel '", opts$ref_panel, "'. Use: ", paste(names(panel_map), collapse = ", ")))
  }
  obj_name <- panel_map[[p_key]]
  env_ref <- new.env(parent = emptyenv())
  utils::data(list = obj_name, package = "EpiDISH", envir = env_ref)
  if (!exists(obj_name, envir = env_ref)) {
    fail(paste0("EpiDISH dataset '", obj_name, "' not found in installed EpiDISH version."))
  }
  ref_mat <- as.matrix(get(obj_name, envir = env_ref))
  ref_source <- paste0("EpiDISH::", obj_name)
}

if (ncol(ref_mat) < 2L) fail("Reference centroid matrix must contain at least 2 cell types.")
cell_types <- colnames(ref_mat)
n_ct <- ncol(ref_mat)

# 3. Intersect probes and compute reference collinearity diagnostics
shared_cpgs <- intersect(rownames(beta_mat), rownames(ref_mat))
if (length(shared_cpgs) < opts$min_overlap) {
  fail(paste0("Insufficient CpG overlap between bulk matrix and reference: ", length(shared_cpgs),
              " < --min_overlap (", opts$min_overlap, "). Check probe ID format (cg* vs chr:pos)."))
}

X_all <- ref_mat[shared_cpgs, , drop = FALSE]
Y_all <- beta_mat[shared_cpgs, , drop = FALSE]

# Drop reference probes with any NA
keep_ref <- stats::complete.cases(X_all)
X_all <- X_all[keep_ref, , drop = FALSE]
Y_all <- Y_all[keep_ref, , drop = FALSE]
if (nrow(X_all) < opts$min_overlap) {
  fail(paste0("Only ", nrow(X_all), " complete reference CpGs remain after dropping NAs."))
}

sv <- svd(X_all)$d
cond_num <- if (tail(sv, 1L) > 0) sv[[1L]] / tail(sv, 1L) else Inf
warnings_out <- character(0)
if (cond_num > 100) {
  warnings_out <- c(warnings_out, sprintf(
    "High reference matrix condition number (kappa = %.1f); closely related cell types may trade off.", cond_num))
}

# 4. Deconvolution engine
solve_cp_sample <- function(X, y, sum_to_one = TRUE) {
  K <- ncol(X)
  Dmat <- crossprod(X) + diag(1e-8, K)
  dvec <- as.numeric(crossprod(X, y))
  if (sum_to_one) {
    # Constraints: sum(w) = 1 (meq = 1) and w_k >= 0
    Amat <- cbind(rep(1, K), diag(K))
    bvec <- c(1, rep(0, K))
    sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = 1L)$solution
    raw_sum <- sum(sol)
    w <- pmax(sol, 0)
    if (sum(w) > 0) w <- w / sum(w)
  } else {
    # Constraints: -sum(w) >= -1 (i.e. sum(w) <= 1) and w_k >= 0
    Amat <- cbind(rep(-1, K), diag(K))
    bvec <- c(-1, rep(0, K))
    sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = 0L)$solution
    w <- pmax(sol, 0)
    raw_sum <- sum(w)
    if (raw_sum > 1) w <- w / raw_sum
  }
  list(w = w, raw_sum = raw_sum)
}

solve_rpc_sample <- function(X, y, sum_to_one = TRUE) {
  fallback_used <- FALSE
  fit <- tryCatch(
    suppressWarnings(MASS::rlm(x = X, y = y, maxit = 100L)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    fallback_used <- TRUE
    if (requireNamespace("quadprog", quietly = TRUE)) {
      res <- solve_cp_sample(X, y, sum_to_one = sum_to_one)
      res$fallback <- TRUE
      return(res)
    }
    K <- ncol(X)
    coef_raw <- as.numeric(solve(crossprod(X) + diag(1e-4, K), crossprod(X, y)))
  } else {
    coef_raw <- as.numeric(stats::coef(fit))
  }
  coef_raw[!is.finite(coef_raw)] <- 0
  w <- pmax(coef_raw, 0)
  raw_sum <- sum(w)
  if (sum_to_one && raw_sum > 0) {
    w <- w / raw_sum
  } else if (!sum_to_one && raw_sum > 1) {
    w <- w / raw_sum
  }
  list(w = w, raw_sum = raw_sum, fallback = fallback_used)
}

samples <- colnames(Y_all)
frac_mat <- matrix(NA_real_, nrow = length(samples), ncol = n_ct, dimnames = list(samples, cell_types))
qc_rows <- vector("list", length(samples))
n_singular_fallbacks <- 0L

if (method == "CBS") {
  if (!requireNamespace("EpiDISH", quietly = TRUE)) {
    fail("Method 'CBS' requires Bioconductor package 'EpiDISH'. Use --method RPC or --method CP for native execution.")
  }
  ep <- EpiDISH::epidish(beta.m = Y_all, ref.m = X_all, method = "CBS")
  est <- ep$estF[, cell_types, drop = FALSE]
  for (i in seq_along(samples)) {
    s <- samples[[i]]
    y <- Y_all[, i]
    ok <- is.finite(y)
    w <- as.numeric(est[s, ])
    frac_mat[i, ] <- w
    yhat <- as.numeric(X_all[ok, , drop = FALSE] %*% w)
    r_val <- if (sum(ok) >= 3L && stats::sd(y[ok]) > 0 && stats::sd(yhat) > 0) stats::cor(y[ok], yhat) else NA_real_
    rmse_val <- sqrt(mean((y[ok] - yhat)^2))
    qc_rows[[i]] <- data.frame(
      sample_id = s, n_overlap_cpgs = nrow(X_all), n_valid_cpgs = sum(ok),
      pearson_r = round(r_val, 4), rmse = round(rmse_val, 5),
      raw_weight_sum = round(sum(w), 4),
      qc_flag = if (is.finite(r_val) && r_val >= 0.70 && rmse_val <= 0.15) "PASS" else "WARN_LOW_FIT",
      stringsAsFactors = FALSE
    )
  }
} else {
  for (i in seq_along(samples)) {
    s <- samples[[i]]
    y <- Y_all[, i]
    ok <- is.finite(y)
    if (sum(ok) < opts$min_overlap) {
      qc_rows[[i]] <- data.frame(
        sample_id = s, n_overlap_cpgs = nrow(X_all), n_valid_cpgs = sum(ok),
        pearson_r = NA_real_, rmse = NA_real_, raw_weight_sum = NA_real_,
        qc_flag = "FAIL_INSUFFICIENT_CPGS", stringsAsFactors = FALSE
      )
      next
    }
    Xs <- X_all[ok, , drop = FALSE]
    ys <- y[ok]
    res <- if (method == "RPC") solve_rpc_sample(Xs, ys, opts$sum_to_one) else solve_cp_sample(Xs, ys, opts$sum_to_one)
    if (isTRUE(res$fallback)) n_singular_fallbacks <- n_singular_fallbacks + 1L
    w <- res$w
    frac_mat[i, ] <- w
    yhat <- as.numeric(Xs %*% w)
    r_val <- if (stats::sd(ys) > 0 && stats::sd(yhat) > 0) stats::cor(ys, yhat) else NA_real_
    rmse_val <- sqrt(mean((ys - yhat)^2))
    flag_val <- if (isTRUE(res$fallback)) {
      "WARN_SINGULAR_FALLBACK"
    } else if (is.finite(r_val) && r_val >= 0.70 && rmse_val <= 0.15) {
      "PASS"
    } else {
      "WARN_LOW_FIT"
    }
    qc_rows[[i]] <- data.frame(
      sample_id = s, n_overlap_cpgs = nrow(X_all), n_valid_cpgs = sum(ok),
      pearson_r = round(r_val, 4), rmse = round(rmse_val, 5),
      raw_weight_sum = round(res$raw_sum, 4),
      qc_flag = flag_val,
      stringsAsFactors = FALSE
    )
  }
}

if (n_singular_fallbacks > 0L) {
  warnings_out <- c(warnings_out, sprintf(
    "%d sample(s) had rank-deficient reference subsets under RPC (due to sample-specific missing CpGs) and fell back to regularized CP.",
    n_singular_fallbacks))
}

frac_df <- data.frame(sample_id = samples, round(frac_mat, 5), check.names = FALSE, stringsAsFactors = FALSE)
if (!opts$sum_to_one) {
  frac_df$unexplained_fraction <- round(pmax(0, 1 - rowSums(frac_mat, na.rm = TRUE)), 5)
}
qc_df <- do.call(rbind, qc_rows)

frac_tsv <- file.path(opts$output_dir, "cell_fractions.tsv")
qc_tsv <- file.path(opts$output_dir, "deconv_qc.tsv")
write_tsv(frac_df, frac_tsv)
write_tsv(qc_df, qc_tsv)

n_low_fit <- sum(qc_df$qc_flag != "PASS", na.rm = TRUE)
if (n_low_fit > 0L) {
  warnings_out <- c(warnings_out, sprintf(
    "%d/%d sample(s) had suboptimal deconvolution fit (r < 0.70 or RMSE > 0.15); check reference tissue match.",
    n_low_fit, nrow(qc_df)))
}

# 5. Optional metadata merge & group-level cell-proportion testing
merged_meta_tsv <- NULL
group_vec <- NULL
group_stats_df <- data.frame()

if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
  if (!(scol %in% colnames(meta))) fail(paste0("sample_col '", scol, "' not found in metadata."))
  meta[[scol]] <- trimws(as.character(meta[[scol]]))

  # Join cell fractions onto metadata for direct downstream --covariates usage
  idx <- match(meta[[scol]], frac_df$sample_id)
  merged <- meta
  for (ct in cell_types) {
    merged[[ct]] <- frac_df[[ct]][idx]
  }
  merged_meta_tsv <- file.path(opts$output_dir, "metadata_with_cell_fractions.tsv")
  write_tsv(merged, merged_meta_tsv)

  if (!is.null(opts$group_col) && nzchar(opts$group_col)) {
    if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col '", opts$group_col, "' not found in metadata."))
    g_map <- stats::setNames(trimws(as.character(meta[[opts$group_col]])), meta[[scol]])
    group_vec <- unname(g_map[samples])
    valid_g <- !is.na(group_vec) & nzchar(group_vec)
    uniq_g <- unique(group_vec[valid_g])
    if (length(uniq_g) >= 2L) {
      stat_rows <- list()
      for (ct in cell_types) {
        vals <- frac_mat[valid_g, ct]
        grps <- factor(group_vec[valid_g])
        ok <- is.finite(vals)
        if (sum(ok) >= 4L && length(unique(grps[ok])) >= 2L) {
          pval <- if (length(unique(grps[ok])) == 2L) {
            suppressWarnings(stats::wilcox.test(vals[ok] ~ grps[ok])$p.value)
          } else {
            suppressWarnings(stats::kruskal.test(vals[ok] ~ grps[ok])$p.value)
          }
          stat_rows[[length(stat_rows) + 1L]] <- data.frame(
            cell_type = ct,
            test = if (length(unique(grps[ok])) == 2L) "Wilcoxon" else "Kruskal-Wallis",
            pvalue = signif(pval, 4),
            stringsAsFactors = FALSE
          )
        }
      }
      if (length(stat_rows) > 0L) {
        group_stats_df <- do.call(rbind, stat_rows)
        group_stats_df$fdr <- signif(stats::p.adjust(group_stats_df$pvalue, method = "BH"), 4)
        write_tsv(group_stats_df, file.path(opts$output_dir, "cell_fraction_group_tests.tsv"))
      }
    }
  }
}

# 6. Publication-grade 2-panel figure
long_df <- do.call(rbind, lapply(cell_types, function(ct) {
  data.frame(
    sample_id = samples,
    cell_type = ct,
    fraction = frac_mat[, ct],
    group = if (!is.null(group_vec)) ifelse(is.na(group_vec), "Unknown", group_vec) else "All",
    stringsAsFactors = FALSE
  )
}))
long_df$cell_type <- factor(long_df$cell_type, levels = cell_types)

# Order samples by group then dominant cell type
ord_idx <- order(if (!is.null(group_vec)) ifelse(is.na(group_vec), "ZZZ", group_vec) else rep("A", length(samples)),
                 -frac_mat[, 1L])
long_df$sample_id <- factor(long_df$sample_id, levels = samples[ord_idx])

pal <- stats::setNames(phi_palette(length(cell_types)), cell_types)

p1 <- ggplot2::ggplot(long_df, ggplot2::aes(x = sample_id, y = fraction, fill = cell_type)) +
  ggplot2::geom_col(width = 0.85) +
  ggplot2::scale_fill_manual(values = pal) +
  ggplot2::scale_y_continuous(expand = c(0, 0), limits = c(0, 1.02)) +
  ggplot2::labs(
    title = paste0("Cell-Type Composition (", method, ")"),
    subtitle = sprintf("n = %d samples | %d overlap CpGs | median r = %.3f",
                       length(samples), nrow(X_all), stats::median(qc_df$pearson_r, na.rm = TRUE)),
    x = "Sample", y = "Estimated Fraction", fill = "Cell Type"
  ) +
  theme_phi(base_size = 10) +
  ggplot2::theme(
    axis.text.x = if (length(samples) <= 30L) ggplot2::element_text(angle = 45, hjust = 1, size = 7.5) else ggplot2::element_blank(),
    legend.position = "bottom"
  )

valid_grp_vals <- if (!is.null(group_vec)) unique(group_vec[!is.na(group_vec) & nzchar(group_vec)]) else character(0)
if (length(valid_grp_vals) >= 2L) {
  long_df_g <- long_df[long_df$group %in% valid_grp_vals, , drop = FALSE]
  p2 <- ggplot2::ggplot(long_df_g, ggplot2::aes(x = cell_type, y = fraction, fill = group)) +
    ggplot2::geom_boxplot(outlier.size = 0.9, alpha = 0.8, position = ggplot2::position_dodge(width = 0.78)) +
    ggplot2::scale_fill_manual(values = phi_palette(length(unique(long_df$group)))) +
    ggplot2::labs(
      title = paste0("Cell Proportions by ", opts$group_col),
      x = "Cell Type", y = "Estimated Fraction", fill = opts$group_col
    ) +
    theme_phi(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), legend.position = "bottom")
} else {
  p2 <- ggplot2::ggplot(qc_df, ggplot2::aes(x = pearson_r, y = rmse, color = qc_flag)) +
    ggplot2::geom_point(size = 2.4, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#64748b") +
    ggplot2::geom_hline(yintercept = 0.15, linetype = "dashed", color = "#64748b") +
    ggplot2::scale_color_manual(values = c("PASS" = "#0f8554", "WARN_LOW_FIT" = "#cc503e", "FAIL_INSUFFICIENT_CPGS" = "#475569")) +
    ggplot2::labs(
      title = "Deconvolution Fit QC",
      x = "Reconstruction Pearson r", y = "Reconstruction RMSE", color = "QC Status"
    ) +
    theme_phi(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")
}

combined <- p1 + p2 + patchwork::plot_layout(widths = c(1.25, 1.0))
fig_path <- file.path(opts$output_dir, "meth_deconv.png")
save_ggplot(combined, fig_path, width = 11.5, height = 5.2)

art1 <- write_artifact(frac_tsv, "meth_deconv", "Estimated Cell-Type Fractions", inputs = opts$matrix)
art2 <- write_artifact(qc_tsv, "meth_deconv", "Deconvolution Reconstruction QC", inputs = opts$matrix)
arts <- list(art1, art2)
if (!is.null(merged_meta_tsv)) {
  arts[[length(arts) + 1L]] <- write_artifact(merged_meta_tsv, "meth_deconv", "Metadata Augmented with Cell Fractions", inputs = c(opts$matrix, opts$metadata))
}

mean_fracs <- as.list(round(colMeans(frac_mat, na.rm = TRUE), 4))

emit(list(
  status = "ok",
  tool = "meth_deconv",
  method = method,
  ref_source = ref_source,
  n_samples = length(samples),
  n_cell_types = n_ct,
  cell_types = cell_types,
  n_overlap_cpgs = nrow(X_all),
  ref_condition_number = round(cond_num, 2),
  median_pearson_r = round(stats::median(qc_df$pearson_r, na.rm = TRUE), 4),
  median_rmse = round(stats::median(qc_df$rmse, na.rm = TRUE), 5),
  n_low_fit_samples = n_low_fit,
  mean_cell_fractions = mean_fracs,
  cell_fractions_tsv = normalizePath(frac_tsv, mustWork = FALSE),
  deconv_qc_tsv = normalizePath(qc_tsv, mustWork = FALSE),
  metadata_with_cell_fractions_tsv = if (!is.null(merged_meta_tsv)) normalizePath(merged_meta_tsv, mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = arts,
  warnings = as.list(warnings_out)
))
