#!/usr/bin/env Rscript
# clin_calibration_dca.R — TRIPOD Calibration Diagnostics (rms::val.prob +
# ResourceSelection::hoslem.test) and Vickers Decision Curve Analysis (dcurves::dca)
# on pre-computed probabilities or leak-free stratified K-fold out-of-fold logistic predictions.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("rms")
require_pkg("ResourceSelection")
require_pkg("dcurves")
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE),
  list(flag = "--prob_col", dest = "prob_col", type = "character", default = NULL),
  list(flag = "--features", dest = "features", type = "character", multi = TRUE, default = NULL),
  list(flag = "--positive_label", dest = "positive_label", type = "character", default = NULL),
  list(flag = "--n_bins", dest = "n_bins", type = "integer", default = 10L),
  list(flag = "--n_folds", dest = "n_folds", type = "integer", default = 5L),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "TRIPOD calibration diagnostics and Vickers Decision Curve Analysis (DCA)")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(as.integer(opts$seed))

df <- read_clinical_table(opts$clinical)
if (!(opts$outcome_col %in% colnames(df))) fail(paste0("outcome_col '", opts$outcome_col, "' not found."))
has_prob <- !is.null(opts$prob_col) && nzchar(opts$prob_col)
has_feat <- length(opts$features) > 0L
if (!has_prob && !has_feat) fail("Provide either --prob_col or --features.")

bin_res <- normalize_binary(df[[opts$outcome_col]], opts$positive_label)
df$.y <- bin_res$y

pred_mode <- NULL
if (has_prob) {
  if (!(opts$prob_col %in% colnames(df))) fail(paste0("prob_col '", opts$prob_col, "' not found."))
  df$.prob <- suppressWarnings(as.numeric(df[[opts$prob_col]]))
  df <- df[!is.na(df$.y) & is.finite(df$.prob) & df$.prob >= 0 & df$.prob <= 1, , drop = FALSE]
  pred_mode <- "precomputed_prob"
} else {
  miss_f <- setdiff(opts$features, colnames(df))
  if (length(miss_f) > 0L) fail(paste0("Features not found: ", paste(miss_f, collapse = ", ")))
  df <- df[!is.na(df$.y) & stats::complete.cases(df[, opts$features, drop = FALSE]), , drop = FALSE]
  for (ft in opts$features) {
    num_v <- suppressWarnings(as.numeric(df[[ft]]))
    if (sum(!is.na(num_v)) >= 0.85 * nrow(df) && length(unique(num_v[!is.na(num_v)])) > 2L) {
      df[[ft]] <- num_v
    } else {
      df[[ft]] <- as.factor(trimws(as.character(df[[ft]])))
    }
  }
  # Leak-free stratified K-fold out-of-fold logistic regression predictions
  k_folds <- max(3L, min(10L, as.integer(opts$n_folds)))
  fold_id <- integer(nrow(df))
  pos_i <- sample(which(df$.y == 1L))
  neg_i <- sample(which(df$.y == 0L))
  fold_id[pos_i] <- rep(seq_len(k_folds), length.out = length(pos_i))
  fold_id[neg_i] <- rep(seq_len(k_folds), length.out = length(neg_i))
  fml <- stats::as.formula(paste0(".y ~ ", paste(paste0("`", opts$features, "`"), collapse = " + ")))
  oof <- rep(NA_real_, nrow(df))
  for (k in seq_len(k_folds)) {
    tr <- df[fold_id != k, , drop = FALSE]
    te <- df[fold_id == k, , drop = FALSE]
    fit <- stats::glm(fml, data = tr, family = stats::binomial())
    oof[fold_id == k] <- as.numeric(stats::predict(fit, newdata = te, type = "response"))
  }
  df$.prob <- pmin(pmax(oof, 1e-6), 1 - 1e-6)
  pred_mode <- paste0("oof_logistic_", k_folds, "fold")
}

if (nrow(df) < 20L || sum(df$.y == 1L) < 5L || sum(df$.y == 0L) < 5L) {
  fail("Need >= 20 valid subjects with >= 5 events and >= 5 non-events for calibration and DCA.")
}

p_clip <- pmin(pmax(df$.prob, 1e-6), 1 - 1e-6)
y <- df$.y

# 1. TRIPOD Calibration via rms::val.prob + Hosmer-Lemeshow
vp <- rms::val.prob(p = p_clip, y = y, pl = FALSE)
brier <- as.numeric(vp[["Brier"]])
prev <- mean(y)
brier_null <- prev * (1 - prev)
scaled_brier_ipa <- 1 - brier / max(1e-12, brier_null)
eo_ratio <- sum(p_clip) / max(1e-12, sum(y))
cal_intercept <- as.numeric(vp[["Intercept"]])
cal_slope <- as.numeric(vp[["Slope"]])
c_stat <- as.numeric(vp[["C (ROC)"]])

n_bins <- max(4L, min(20L, as.integer(opts$n_bins)))
hl <- tryCatch(ResourceSelection::hoslem.test(y, p_clip, g = n_bins), error = function(e) NULL)
hl_p <- if (!is.null(hl)) signif(as.numeric(hl$p.value), 4) else NA_real_

# Quantile calibration bins table
brks <- unique(stats::quantile(p_clip, probs = seq(0, 1, length.out = n_bins + 1L), na.rm = TRUE))
bin_fac <- cut(p_clip, breaks = brks, include.lowest = TRUE)
bin_df <- do.call(rbind, lapply(levels(bin_fac), function(lv) {
  idx <- which(bin_fac == lv)
  n_b <- length(idx)
  obs <- mean(y[idx])
  se <- sqrt(obs * (1 - obs) / max(1L, n_b))
  data.frame(
    bin = lv,
    n = n_b,
    mean_pred = round(mean(p_clip[idx]), 4),
    obs_rate = round(obs, 4),
    ci_low = round(max(0, obs - 1.96 * se), 4),
    ci_high = round(min(1, obs + 1.96 * se), 4),
    stringsAsFactors = FALSE
  )
}))
cal_tsv <- file.path(opts$output_dir, "calibration_bins.tsv")
write_tsv(bin_df, cal_tsv)

# 2. Vickers Decision Curve Analysis via dcurves::dca
dca_data <- data.frame(outcome = y, model_prob = p_clip)
dca_res <- dcurves::dca(outcome ~ model_prob, data = dca_data, thresholds = seq(0.01, 0.80, by = 0.01))
dca_tbl <- as.data.frame(dca_res$dca)
dca_tsv <- file.path(opts$output_dir, "dca_curve.tsv")
write_tsv(dca_tbl, dca_tsv)

# 3. Dual-panel Calibration + DCA plot
p_cal <- ggplot2::ggplot(bin_df, ggplot2::aes(x = mean_pred, y = obs_rate)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#64748b", linewidth = 0.8) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high), width = 0.02, color = "#1d6996", linewidth = 0.7) +
  ggplot2::geom_line(color = "#1d6996", linewidth = 1.0) +
  ggplot2::geom_point(color = "#cc503e", size = 2.8) +
  ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::labs(
    title = "TRIPOD Calibration Curve",
    subtitle = sprintf("C=%.3f | Brier=%.3f (IPA=%.1f%%) | Slope=%.2f | HL p=%s", c_stat, brier, 100 * scaled_brier_ipa, cal_slope, hl_p),
    x = "Predicted Probability", y = "Observed Event Proportion"
  ) +
  theme_phi(base_size = 10)

dca_plot_df <- dca_tbl[!is.na(dca_tbl$net_benefit), , drop = FALSE]
p_dca <- ggplot2::ggplot(dca_plot_df, ggplot2::aes(x = threshold, y = net_benefit, color = label)) +
  ggplot2::geom_line(linewidth = 1.05) +
  ggplot2::scale_color_manual(values = phi_palette(length(unique(dca_plot_df$label)), "Prism")) +
  ggplot2::coord_cartesian(ylim = c(-0.05, max(prev, max(dca_plot_df$net_benefit, na.rm = TRUE)) * 1.15)) +
  ggplot2::labs(
    title = "Decision Curve Analysis (Vickers DCA)",
    subtitle = "Higher Net Benefit indicates superior clinical utility",
    x = "Threshold Probability", y = "Net Benefit", color = NULL
  ) +
  theme_phi(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "calibration_dca.png")
save_ggplot(p_cal + p_dca, fig_path, width = 11.4, height = 5.4)

art1 <- write_artifact(cal_tsv, "clin_calibration_dca", "Calibration Bins Table", inputs = opts$clinical)
art2 <- write_artifact(dca_tsv, "clin_calibration_dca", "Decision Curve Analysis Table", inputs = opts$clinical)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  prediction_mode = pred_mode,
  n_complete = nrow(df),
  prevalence = round(prev, 4),
  c_statistic = round(c_stat, 4),
  brier_score = round(brier, 4),
  scaled_brier_ipa = round(scaled_brier_ipa, 4),
  eo_ratio = round(eo_ratio, 4),
  calibration_intercept = round(cal_intercept, 4),
  calibration_slope = round(cal_slope, 4),
  hosmer_lemeshow_pvalue = hl_p,
  calibration_tsv = normalizePath(cal_tsv, mustWork = FALSE),
  dca_tsv = normalizePath(dca_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
