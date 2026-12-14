#!/usr/bin/env Rscript
# clin_nomogram.R — Multivariable Cox PH or Logistic Clinical Prediction Nomogram
# powered by rms::cph / rms::lrm + rms::nomogram + rms::validate (bootstrap optimism-corrected C-index).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("rms")
require_pkg("survival")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--predictors", dest = "predictors", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE),
  list(flag = "--model_type", dest = "model_type", type = "character", default = "auto"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = NULL),
  list(flag = "--landmarks", dest = "landmarks", type = "character", multi = TRUE, default = NULL),
  list(flag = "--time_label", dest = "time_label", type = "character", default = NULL),
  list(flag = "--n_boot", dest = "n_boot", type = "integer", default = 100L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Build Cox PH or Logistic clinical nomogram with rms::nomogram and bootstrap validation")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
if (length(opts$predictors) < 2L || length(opts$predictors) > 12L) {
  fail("Provide between 2 and 12 predictors via --predictors.")
}
miss_p <- setdiff(c(opts$outcome_col, opts$predictors), colnames(df))
if (length(miss_p) > 0L) fail(paste0("Columns not found: ", paste(miss_p, collapse = ", ")))

mtype <- tolower(trimws(opts$model_type))
if (mtype == "auto") {
  mtype <- if (!is.null(opts$time_col) && nzchar(opts$time_col)) "cox" else "logistic"
}
if (!(mtype %in% c("cox", "logistic"))) fail("--model_type must be auto, cox, or logistic.")

# Prepare modeling data frame with clean syntactic column names for rms::datadist
safe_names <- make.names(opts$predictors, unique = TRUE)
name_map <- setNames(safe_names, opts$predictors)

work <- data.frame(row.names = seq_len(nrow(df)))
for (i in seq_along(opts$predictors)) {
  orig <- opts$predictors[[i]]
  sn <- safe_names[[i]]
  v <- df[[orig]]
  num_v <- suppressWarnings(as.numeric(v))
  n_nz <- sum(!is.na(v) & nzchar(trimws(as.character(v))))
  if (sum(!is.na(num_v)) >= 0.85 * max(1L, n_nz) && length(unique(num_v[!is.na(num_v)])) > 3L) {
    work[[sn]] <- num_v
  } else {
    work[[sn]] <- as.factor(trimws(as.character(v)))
  }
}

if (mtype == "cox") {
  if (is.null(opts$time_col) || !(opts$time_col %in% colnames(df))) {
    fail("--time_col is required for Cox nomogram.")
  }
  work$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
  work$.event <- normalize_event(df[[opts$outcome_col]])
  work <- work[!is.na(work$.time) & is.finite(work$.time) & work$.time > 0 & !is.na(work$.event) & stats::complete.cases(work), , drop = FALSE]
  if (nrow(work) < 15L || sum(work$.event == 1L) < 8L) fail("Insufficient events/subjects for Cox nomogram.")
} else {
  bin_res <- normalize_binary(df[[opts$outcome_col]])
  work$.y <- bin_res$y
  work <- work[!is.na(work$.y) & stats::complete.cases(work), , drop = FALSE]
  if (nrow(work) < 15L || sum(work$.y == 1L) < 5L || sum(work$.y == 0L) < 5L) fail("Insufficient cases/controls for Logistic nomogram.")
}

dd <- rms::datadist(work)
assign("dd", dd, envir = .GlobalEnv)
options(datadist = "dd")

rhs <- paste(safe_names, collapse = " + ")
warnings_out <- character(0)
n_boot <- max(20L, min(500L, as.integer(opts$n_boot)))

if (mtype == "cox") {
  fml <- stats::as.formula(paste0("survival::Surv(.time, .event) ~ ", rhs))
  fit <- rms::cph(fml, data = work, x = TRUE, y = TRUE, surv = TRUE)
  surv_fn <- rms::Survival(fit)
  lm_times <- suppressWarnings(as.numeric(opts$landmarks))
  lm_times <- sort(unique(lm_times[is.finite(lm_times) & lm_times > 0 & lm_times < max(work$.time)]))
  if (length(lm_times) == 0L) {
    lm_times <- unique(round(stats::quantile(work$.time, probs = c(0.25, 0.50, 0.75), na.rm = TRUE), 1))
    lm_times <- lm_times[lm_times > 0]
  }
  t_lbl <- if (!is.null(opts$time_label) && nzchar(opts$time_label)) opts$time_label else infer_time_unit(work$.time)
  fun_list <- lapply(lm_times, function(tt) { force(tt); function(lp) surv_fn(tt, lp) })
  fun_labels <- paste0(lm_times, "-", t_lbl, " Survival")
  nom <- rms::nomogram(fit, fun = fun_list, funlabel = fun_labels, lp = TRUE)
  val <- tryCatch(rms::validate(fit, B = n_boot), error = function(e) NULL)
  c_apparent <- round((fit$stats[["Dxy"]] + 1) / 2, 4)
  c_corrected <- if (!is.null(val) && "Dxy" %in% rownames(val)) round((val["Dxy", "index.corrected"] + 1) / 2, 4) else NA_real_
  n_events <- sum(work$.event == 1L)
} else {
  fml <- stats::as.formula(paste0(".y ~ ", rhs))
  fit <- rms::lrm(fml, data = work, x = TRUE, y = TRUE)
  nom <- rms::nomogram(fit, fun = stats::plogis, funlabel = "Predicted Event Probability", lp = TRUE)
  val <- tryCatch(rms::validate(fit, B = n_boot), error = function(e) NULL)
  c_apparent <- round(fit$stats[["C"]], 4)
  c_corrected <- if (!is.null(val) && "Dxy" %in% rownames(val)) round((val["Dxy", "index.corrected"] + 1) / 2, 4) else NA_real_
  n_events <- min(sum(work$.y == 1L), sum(work$.y == 0L))
}

epv <- round(n_events / max(1L, length(fit$coefficients)), 2)
if (epv < 10) warnings_out <- c(warnings_out, paste0("Low EPV (", epv, " < 10); bootstrap optimism-corrected C-index should be reported."))

# Export points scorecard from nomogram object
score_rows <- list()
for (sn in safe_names) {
  if (!is.null(nom[[sn]])) {
    vals <- nom[[sn]][[1L]]
    pts <- nom[[sn]]$points
    score_rows[[length(score_rows) + 1L]] <- data.frame(
      predictor = sn,
      value = as.character(vals),
      points = round(as.numeric(pts), 2),
      stringsAsFactors = FALSE
    )
  }
}
score_df <- do.call(rbind, score_rows)
score_tsv <- file.path(opts$output_dir, "nomogram_points_scorecard.tsv")
write_tsv(score_df, score_tsv)

# Export Total Points lookup table
tp_df <- data.frame(
  total_points = round(as.numeric(nom$total.points$x), 2),
  linear_predictor = round(as.numeric(nom$lp$x), 4),
  stringsAsFactors = FALSE
)
# Ensure equal length if rms returns different tick grids
if (nrow(tp_df) == 0L || length(nom$total.points$x) != length(nom$lp$x)) {
  lp_seq <- seq(min(fit$linear.predictors), max(fit$linear.predictors), length.out = 25L)
  scale_pt <- attr(nom, "info")$lp.at
  tp_df <- data.frame(linear_predictor = round(lp_seq, 4), stringsAsFactors = FALSE)
  if (mtype == "logistic") tp_df$predicted_prob <- round(stats::plogis(lp_seq), 4)
}
lookup_tsv <- file.path(opts$output_dir, "nomogram_total_points_lookup.tsv")
write_tsv(tp_df, lookup_tsv)

# Render crisp nomogram PNG
fig_path <- file.path(opts$output_dir, "clinical_nomogram.png")
open_png_device(fig_path, width = 10.5, height = max(5.5, 0.65 * (length(safe_names) + 4L)), res = 300)
par(mar = c(2, 2, 3, 2))
plot(nom, xfrac = 0.28, cex.axis = 0.85, cex.var = 0.95)
title(main = paste0("Clinical Prediction Nomogram (", toupper(mtype), ", Apparent C=", c_apparent,
                    if (is.finite(c_corrected)) paste0(", Optimism-Corrected C=", c_corrected) else "", ")"))
grDevices::dev.off()

art1 <- write_artifact(score_tsv, "clin_nomogram", "Nomogram Points Scorecard", inputs = opts$clinical)
art2 <- write_artifact(fig_path, "clin_nomogram", "Clinical Prediction Nomogram Figure", inputs = opts$clinical)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  model_type = mtype,
  n_complete = nrow(work),
  n_events = n_events,
  epv = epv,
  c_index_apparent = c_apparent,
  c_index_bootstrap_corrected = c_corrected,
  n_bootstrap = n_boot,
  scorecard_tsv = normalizePath(score_tsv, mustWork = FALSE),
  lookup_tsv = normalizePath(lookup_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2),
  warnings = as.list(warnings_out)
))
