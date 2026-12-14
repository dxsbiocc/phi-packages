#!/usr/bin/env Rscript
# Feature-level QC filtering: pooled-QC RSD, detection rate, and optional blank fold-change.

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
       help = "Input feature intensity table TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Group column in metadata (default group)"),
  list(flag = "--qc_label", dest = "qc_label", type = "character", default = NULL,
       help = "Group label identifying pooled QC samples"),
  list(flag = "--blank_label", dest = "blank_label", type = "character", default = NULL,
       help = "Group label identifying blank samples"),
  list(flag = "--max_qc_rsd", dest = "max_qc_rsd", type = "double", default = 0.30,
       help = "Maximum allowed pooled-QC relative standard deviation (default 0.30 = 30%)"),
  list(flag = "--min_detection", dest = "min_detection", type = "double", default = 0.80,
       help = "Minimum non-missing positive detection fraction (default 0.80)"),
  list(flag = "--per_group_detection", dest = "per_group_detection", type = "logical", default = TRUE,
       help = "Pass detection rate if met in at least one biological group (default true)"),
  list(flag = "--blank_fold", dest = "blank_fold", type = "double", default = 3.0,
       help = "Minimum median(bio)/median(blank) ratio when blank samples exist (default 3.0; 0 disables)"),
  list(flag = "--require_qc", dest = "require_qc", type = "logical", default = TRUE,
       help = "Fail if fewer than 2 pooled QC samples are found (default true)"),
  list(flag = "--drop_blanks", dest = "drop_blanks", type = "logical", default = TRUE,
       help = "Drop blank sample columns from filtered output matrix (default true)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for filtered feature table, report, and RSD plot")
), description = "Filter LC-MS features by pooled-QC RSD, detection rate, and blank ratio")

ft <- read_feature_table(opts$input)
mat <- ft$intensity_mat
meta_obj <- if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  read_metadata_table(opts$metadata, opts$sample_col)
} else {
  NULL
}

qc_info <- detect_qc_blank(
  ft$sample_names,
  meta_df = if (!is.null(meta_obj)) meta_obj$df else NULL,
  sample_col = if (!is.null(meta_obj)) meta_obj$sample_col else NULL,
  group_col = opts$group_col,
  qc_label = opts$qc_label,
  blank_label = opts$blank_label
)

has_qc <- length(qc_info$qc) >= 2L
if (!has_qc && isTRUE(opts$require_qc)) {
  fail(
    sprintf("Pooled QC RSD filtering requires >= 2 QC samples, found %d.", length(qc_info$qc)),
    fix = "Provide --metadata with --group_col / --qc_label, or pass --require_qc false to run detection-only filtering."
  )
}
if (length(qc_info$bio) == 0L) {
  fail("No biological samples remain after separating QC and blank samples.")
}

n_feat <- nrow(mat)
# 1. QC RSD
qc_rsd <- rep(NA_real_, n_feat)
qc_det <- rep(NA_real_, n_feat)
if (has_qc) {
  qmat <- mat[, qc_info$qc, drop = FALSE]
  qc_det <- apply(qmat, 1L, function(x) mean(is.finite(x) & x > 0))
  qc_rsd <- apply(qmat, 1L, function(x) {
    v <- x[is.finite(x) & x > 0]
    if (length(v) < 2L) return(NA_real_)
    m <- mean(v)
    if (m <= 0) return(NA_real_)
    stats::sd(v) / m
  })
}
pass_qc_rsd <- if (has_qc) {
  !is.na(qc_rsd) & (qc_rsd <= opts$max_qc_rsd) & (qc_det >= opts$min_detection)
} else {
  rep(TRUE, n_feat)
}

# 2. Biological detection rate (overall or max across biological groups)
bmat <- mat[, qc_info$bio, drop = FALSE]
overall_det <- apply(bmat, 1L, function(x) mean(is.finite(x) & x > 0))
det_metric <- overall_det

if (isTRUE(opts$per_group_detection) && !is.null(meta_obj) && (opts$group_col %in% colnames(meta_obj$df))) {
  idx <- match(qc_info$bio, meta_obj$df[[meta_obj$sample_col]])
  grps <- as.character(meta_obj$df[[opts$group_col]][idx])
  valid_grps <- unique(grps[!is.na(grps) & nzchar(trimws(grps))])
  if (length(valid_grps) >= 1L) {
    grp_dets <- sapply(valid_grps, function(g) {
      cols_g <- which(grps == g)
      apply(bmat[, cols_g, drop = FALSE], 1L, function(x) mean(is.finite(x) & x > 0))
    })
    if (!is.matrix(grp_dets)) grp_dets <- matrix(grp_dets, nrow = n_feat)
    det_metric <- apply(grp_dets, 1L, max, na.rm = TRUE)
  }
}
pass_det <- det_metric >= opts$min_detection

# 3. Blank ratio
blank_ratio <- rep(NA_real_, n_feat)
pass_blank <- rep(TRUE, n_feat)
if (length(qc_info$blank) >= 1L && opts$blank_fold > 0) {
  blmat <- mat[, qc_info$blank, drop = FALSE]
  bio_med <- apply(bmat, 1L, function(x) {
    v <- x[is.finite(x) & x > 0]
    if (length(v) == 0L) 0 else stats::median(v)
  })
  bl_med <- apply(blmat, 1L, function(x) {
    v <- x[is.finite(x) & x > 0]
    if (length(v) == 0L) 0 else stats::median(v)
  })
  blank_ratio <- ifelse(bl_med <= 0, Inf, bio_med / bl_med)
  pass_blank <- blank_ratio >= opts$blank_fold
}

keep <- pass_qc_rsd & pass_det & pass_blank

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
keep_cols <- if (isTRUE(opts$drop_blanks)) setdiff(colnames(mat), qc_info$blank) else colnames(mat)
filtered_mat <- mat[keep, keep_cols, drop = FALSE]
filtered_df <- build_feature_output_df(ft$annot_df, filtered_mat)

report_df <- data.frame(
  feature_id = ft$feature_ids,
  mz = ft$mz,
  rt = ft$rt,
  qc_rsd = round(qc_rsd, 5),
  qc_detection = round(qc_det, 4),
  bio_detection = round(det_metric, 4),
  blank_ratio = ifelse(is.infinite(blank_ratio), Inf, round(blank_ratio, 3)),
  pass_qc_rsd = pass_qc_rsd,
  pass_detection = pass_det,
  pass_blank = pass_blank,
  retained = keep,
  stringsAsFactors = FALSE
)

filt_path <- file.path(opts$output_dir, "qc_filtered_matrix.tsv")
rep_path <- file.path(opts$output_dir, "qc_feature_report.tsv")
plot_path <- file.path(opts$output_dir, "qc_rsd_distribution.png")

write_tsv_utf8(filtered_df, filt_path)
write_tsv_utf8(report_df, rep_path)

# Diagnostic plot
if (has_qc && any(is.finite(qc_rsd))) {
  pdf_df <- data.frame(
    qc_rsd = pmin(qc_rsd[is.finite(qc_rsd)], 1.5),
    status = ifelse(keep[is.finite(qc_rsd)], "Retained", "Filtered")
  )
  p <- ggplot(pdf_df, aes(x = qc_rsd * 100, fill = status)) +
    geom_histogram(bins = 35, alpha = 0.85, position = "identity") +
    geom_vline(xintercept = opts$max_qc_rsd * 100, linetype = "dashed", colour = "#cc503e", linewidth = 0.8) +
    scale_fill_manual(values = c(Retained = "#1d6996", Filtered = "#cbd5e1")) +
    labs(
      title = "Pooled-QC Feature RSD Distribution",
      subtitle = sprintf("Retained %d / %d features (RSD <= %.0f%%, det >= %.0f%%)",
                         sum(keep), n_feat, opts$max_qc_rsd * 100, opts$min_detection * 100),
      x = "Pooled-QC RSD (%)", y = "Feature Count", fill = "QC Status"
    ) +
    theme_phi(base_size = 11)
} else {
  pdf_df <- data.frame(
    det = det_metric * 100,
    status = ifelse(keep, "Retained", "Filtered")
  )
  p <- ggplot(pdf_df, aes(x = det, fill = status)) +
    geom_histogram(bins = 25, alpha = 0.85) +
    geom_vline(xintercept = opts$min_detection * 100, linetype = "dashed", colour = "#cc503e", linewidth = 0.8) +
    scale_fill_manual(values = c(Retained = "#1d6996", Filtered = "#cbd5e1")) +
    labs(title = "Feature Detection Rate Distribution", x = "Detection Rate (%)", y = "Feature Count", fill = "Status") +
    theme_phi(base_size = 11)
}
save_ggplot(p, plot_path, width = 7.2, height = 4.8)

artifacts <- list(
  filtered_matrix = write_artifact(
    filt_path, tool = "mb_qc", title = "QC-filtered feature matrix",
    inputs = c(opts$input, opts$metadata %||% ""),
    parameters = list(max_qc_rsd = opts$max_qc_rsd, min_detection = opts$min_detection, blank_fold = opts$blank_fold),
    shape = list(rows = nrow(filtered_df), cols = ncol(filtered_df)),
    scientific_context = list(valueSemantics = "raw_intensity", sampleIds = colnames(filtered_mat))
  ),
  feature_report = write_artifact(rep_path, tool = "mb_qc", title = "Per-feature QC report", inputs = opts$input),
  rsd_plot = write_artifact(plot_path, tool = "mb_qc", title = "QC RSD distribution plot", inputs = opts$input)
)

emit(list(
  tool = "mb_qc",
  n_features_in = as.integer(n_feat),
  n_features_retained = as.integer(sum(keep)),
  n_removed_qc_rsd = as.integer(sum(!pass_qc_rsd)),
  n_removed_detection = as.integer(sum(!pass_det)),
  n_removed_blank = as.integer(sum(!pass_blank)),
  n_qc_samples = length(qc_info$qc),
  n_blank_samples = length(qc_info$blank),
  n_bio_samples = length(qc_info$bio),
  median_qc_rsd_before = if (has_qc && any(is.finite(qc_rsd))) round(stats::median(qc_rsd, na.rm = TRUE), 4) else NULL,
  median_qc_rsd_after = if (has_qc && any(is.finite(qc_rsd[keep]))) round(stats::median(qc_rsd[keep], na.rm = TRUE), 4) else NULL,
  artifacts = artifacts
))
