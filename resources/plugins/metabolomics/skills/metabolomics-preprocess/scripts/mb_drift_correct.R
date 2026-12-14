#!/usr/bin/env Rscript
# QC-RLSC (Quality Control-based Robust LOESS Signal Correction) injection-order drift correction.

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
       help = "Input feature intensity table TSV/CSV (linear intensity scale)"),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE,
       help = "Sample metadata TSV/CSV containing injection order and group columns"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Group column in metadata (default group)"),
  list(flag = "--order_col", dest = "order_col", type = "character", default = "injection_order",
       help = "Numeric injection order column in metadata (default injection_order)"),
  list(flag = "--batch_col", dest = "batch_col", type = "character", default = NULL,
       help = "Optional analytical batch column (fits LOESS per batch and aligns batch medians)"),
  list(flag = "--qc_label", dest = "qc_label", type = "character", default = NULL,
       help = "Explicit group label for pooled QC samples (auto-detected if omitted)"),
  list(flag = "--span", dest = "span", type = "double", default = 0.75,
       help = "LOESS smoothing span (default 0.75)"),
  list(flag = "--degree", dest = "degree", type = "integer", default = 1L,
       help = "LOESS local polynomial degree: 1 (linear, default) or 2 (quadratic)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for drift-corrected matrix, report, and QC comparison plot")
), description = "Correct LC-MS injection-order signal drift using robust QC-RLSC LOESS")

ft <- read_feature_table(opts$input)
mat <- ft$intensity_mat
meta <- read_metadata_table(opts$metadata, opts$sample_col)
mdf <- meta$df
scol <- meta$sample_col

if (!(opts$order_col %in% colnames(mdf))) {
  fail(sprintf("order_col '%s' not found in metadata columns: %s", opts$order_col, paste(colnames(mdf), collapse = ", ")))
}

idx <- match(colnames(mat), mdf[[scol]])
if (any(is.na(idx))) {
  missing_s <- colnames(mat)[is.na(idx)]
  fail(sprintf("Samples in feature table missing from metadata: %s", paste(head(missing_s, 10), collapse = ", ")))
}
mdf_aligned <- mdf[idx, , drop = FALSE]
inj_order <- suppressWarnings(as.numeric(mdf_aligned[[opts$order_col]]))
if (any(!is.finite(inj_order))) {
  fail(sprintf("Non-numeric or missing values found in injection order column '%s'.", opts$order_col))
}

qc_info <- detect_qc_blank(
  colnames(mat), meta_df = mdf_aligned, sample_col = scol,
  group_col = opts$group_col, qc_label = opts$qc_label
)
qc_mask <- colnames(mat) %in% qc_info$qc
if (sum(qc_mask) < 3L) {
  fail(sprintf("QC-RLSC drift correction requires >= 3 pooled QC injections, found %d.", sum(qc_mask)))
}

batches <- if (!is.null(opts$batch_col) && nzchar(opts$batch_col)) {
  if (!(opts$batch_col %in% colnames(mdf_aligned))) {
    fail(sprintf("batch_col '%s' not found in metadata.", opts$batch_col))
  }
  as.character(mdf_aligned[[opts$batch_col]])
} else {
  rep("batch1", ncol(mat))
}

fit_qc_loess <- function(x_all, y_all, is_qc, span, degree) {
  ok_qc <- is_qc & is.finite(y_all) & (y_all > 0)
  n_qc <- sum(ok_qc)
  if (n_qc < 3L) return(y_all)

  xq <- x_all[ok_qc]
  yq <- y_all[ok_qc]
  target_med <- stats::median(yq)
  if (!is.finite(target_med) || target_med <= 0) return(y_all)

  # Clamp query x to QC injection range to avoid wild polynomial extrapolation at run edges
  x_clamped <- pmin(pmax(x_all, min(xq)), max(xq))

  pred <- NULL
  if (n_qc >= 6L && length(unique(xq)) >= 6L) {
    eff_span <- max(span, min(1.0, (degree + 3.5) / n_qc))
    fit <- tryCatch(
      stats::loess(
        yq ~ xq,
        span = eff_span,
        degree = min(as.integer(degree), 2L),
        family = "symmetric",
        control = stats::loess.control(surface = "direct")
      ),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      pred <- tryCatch(as.numeric(stats::predict(fit, newdata = data.frame(xq = x_clamped))), error = function(e) NULL)
    }
  } else if (length(unique(xq)) >= 2L) {
    # With 3-5 QC injections, robust LOESS overfits or drops edge leverage points; fit linear drift instead
    lm_fit <- tryCatch(stats::lm(yq ~ xq), error = function(e) NULL)
    if (!is.null(lm_fit)) {
      pred <- tryCatch(as.numeric(stats::predict(lm_fit, newdata = data.frame(xq = x_clamped))), error = function(e) NULL)
    }
  }
  if (is.null(pred) || all(!is.finite(pred))) {
    pred <- rep(target_med, length(x_all))
  }
  # Floor predicted trend at 10% of QC median to prevent division instability
  floor_val <- max(1e-9, 0.1 * target_med)
  pred[!is.finite(pred) | pred < floor_val] <- target_med
  out <- y_all
  valid <- is.finite(y_all) & (y_all > 0)
  out[valid] <- (y_all[valid] / pred[valid]) * target_med
  # Guard: never degrade QC RSD relative to uncorrected values
  rsd_in <- stats::sd(yq) / mean(yq)
  yq_out <- out[ok_qc]
  rsd_out <- if (length(yq_out) >= 2L && mean(yq_out) > 0) stats::sd(yq_out) / mean(yq_out) else Inf
  if (!is.finite(rsd_out) || rsd_out > rsd_in + 1e-6) {
    return(y_all)
  }
  out
}

rsd_vec <- function(m, mask) {
  apply(m[, mask, drop = FALSE], 1L, function(x) {
    v <- x[is.finite(x) & x > 0]
    if (length(v) < 2L) return(NA_real_)
    mu <- mean(v)
    if (mu <= 0) return(NA_real_)
    stats::sd(v) / mu
  })
}

rsd_before <- rsd_vec(mat, qc_mask)
corr_mat <- mat

uniq_batches <- unique(batches)
for (i in seq_len(nrow(mat))) {
  y <- as.numeric(mat[i, ])
  global_qc_vals <- y[qc_mask & is.finite(y) & y > 0]
  global_med <- if (length(global_qc_vals) > 0L) stats::median(global_qc_vals) else NA_real_

  y_out <- y
  for (b in uniq_batches) {
    b_idx <- which(batches == b)
    yb <- y[b_idx]
    xb <- inj_order[b_idx]
    qb <- qc_mask[b_idx]
    yb_corr <- fit_qc_loess(xb, yb, qb, span = opts$span, degree = opts$degree)
    # Align per-batch QC median to global QC median if multi-batch
    if (length(uniq_batches) > 1L && is.finite(global_med) && global_med > 0) {
      b_qc_med <- stats::median(yb_corr[qb & is.finite(yb_corr) & yb_corr > 0], na.rm = TRUE)
      if (is.finite(b_qc_med) && b_qc_med > 0) {
        valid_b <- is.finite(yb_corr) & yb_corr > 0
        yb_corr[valid_b] <- yb_corr[valid_b] * (global_med / b_qc_med)
      }
    }
    y_out[b_idx] <- yb_corr
  }
  corr_mat[i, ] <- y_out
}

rsd_after <- rsd_vec(corr_mat, qc_mask)
rescued <- sum(!is.na(rsd_before) & !is.na(rsd_after) & rsd_before > 0.30 & rsd_after <= 0.30)
improved <- sum(!is.na(rsd_before) & !is.na(rsd_after) & rsd_after < rsd_before)

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
corr_df <- build_feature_output_df(ft$annot_df, corr_mat)
rep_df <- data.frame(
  feature_id = ft$feature_ids,
  mz = ft$mz,
  rt = ft$rt,
  qc_rsd_before = round(rsd_before, 5),
  qc_rsd_after = round(rsd_after, 5),
  rsd_delta = round(rsd_after - rsd_before, 5),
  rescued_30pct = !is.na(rsd_before) & !is.na(rsd_after) & rsd_before > 0.30 & rsd_after <= 0.30,
  stringsAsFactors = FALSE
)

mat_path <- file.path(opts$output_dir, "drift_corrected_matrix.tsv")
rep_path <- file.path(opts$output_dir, "drift_feature_report.tsv")
plot_path <- file.path(opts$output_dir, "drift_qc_comparison.png")

write_tsv_utf8(corr_df, mat_path)
write_tsv_utf8(rep_df, rep_path)

valid_rsd <- is.finite(rsd_before) & is.finite(rsd_after)
if (any(valid_rsd)) {
  p_df <- data.frame(
    before = pmin(rsd_before[valid_rsd] * 100, 150),
    after = pmin(rsd_after[valid_rsd] * 100, 150),
    status = ifelse(rsd_after[valid_rsd] <= 0.30, "After <= 30%", "After > 30%")
  )
  p <- ggplot(p_df, aes(x = before, y = after, colour = status)) +
    geom_point(alpha = 0.7, size = 1.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#64748b") +
    geom_hline(yintercept = 30, linetype = "dotted", colour = "#cc503e") +
    geom_vline(xintercept = 30, linetype = "dotted", colour = "#cc503e") +
    scale_colour_manual(values = c("After <= 30%" = "#0f8554", "After > 30%" = "#cc503e")) +
    labs(
      title = "QC-RLSC Drift Correction: Feature QC RSD Before vs After",
      subtitle = sprintf("Median QC RSD: %.1f%% -> %.1f%% | Rescued (<=30%%): %d features",
                         stats::median(rsd_before, na.rm = TRUE) * 100,
                         stats::median(rsd_after, na.rm = TRUE) * 100,
                         rescued),
      x = "QC RSD Before (%)", y = "QC RSD After (%)", colour = "Post-QC Status"
    ) +
    theme_phi(base_size = 11)
  save_ggplot(p, plot_path, width = 7.0, height = 5.4)
} else {
  p <- ggplot() + annotate("text", x = 0, y = 0, label = "Insufficient finite QC RSD values") + theme_void()
  save_ggplot(p, plot_path, width = 6.0, height = 4.0)
}

artifacts <- list(
  corrected_matrix = write_artifact(
    mat_path, tool = "mb_drift_correct", title = "QC-RLSC drift-corrected feature matrix",
    inputs = c(opts$input, opts$metadata),
    parameters = list(span = opts$span, degree = opts$degree, order_col = opts$order_col, batch_col = opts$batch_col),
    shape = list(rows = nrow(corr_df), cols = ncol(corr_df)),
    scientific_context = list(valueSemantics = "normalized", sampleIds = colnames(corr_mat))
  ),
  feature_report = write_artifact(rep_path, tool = "mb_drift_correct", title = "Drift correction QC RSD report", inputs = opts$input),
  qc_comparison_plot = write_artifact(plot_path, tool = "mb_drift_correct", title = "QC RSD before vs after drift correction", inputs = opts$input)
)

emit(list(
  tool = "mb_drift_correct",
  n_features = as.integer(nrow(corr_mat)),
  n_samples = as.integer(ncol(corr_mat)),
  n_qc_samples = as.integer(sum(qc_mask)),
  n_batches = length(uniq_batches),
  median_qc_rsd_before = round(stats::median(rsd_before, na.rm = TRUE), 4),
  median_qc_rsd_after = round(stats::median(rsd_after, na.rm = TRUE), 4),
  n_features_improved = as.integer(improved),
  n_features_rescued_30pct = as.integer(rescued),
  artifacts = artifacts
))
