#!/usr/bin/env Rscript
# clin_diagnostic_roc.R — Diagnostic ROC & Precision-Recall evaluation powered by
# pROC (exact DeLong 95% CIs & paired DeLong Z-test with BH-FDR) and PRROC (PR-AUC
# with stratified bootstrap 95% CI), plus 2x2 diagnostic metrics with Wilson 95% CIs.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("pROC")
require_pkg("PRROC")
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE),
  list(flag = "--predictors", dest = "predictors", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--positive_label", dest = "positive_label", type = "character", default = NULL),
  list(flag = "--threshold", dest = "threshold", type = "double", default = NA_real_),
  list(flag = "--n_bootstrap", dest = "n_bootstrap", type = "integer", default = 500L),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Diagnostic ROC (DeLong CI & test), PR-AUC, and 2x2 metrics via pROC + PRROC")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(as.integer(opts$seed))

df <- read_clinical_table(opts$clinical)
if (!(opts$outcome_col %in% colnames(df))) fail(paste0("outcome_col '", opts$outcome_col, "' not found."))
miss_p <- setdiff(opts$predictors, colnames(df))
if (length(miss_p) > 0L) fail(paste0("Predictors not found: ", paste(miss_p, collapse = ", ")))

bin_res <- normalize_binary(df[[opts$outcome_col]], opts$positive_label)
df$.y <- bin_res$y
for (pr in opts$predictors) df[[pr]] <- suppressWarnings(as.numeric(df[[pr]]))
df <- df[!is.na(df$.y) & stats::complete.cases(df[, opts$predictors, drop = FALSE]), , drop = FALSE]
if (nrow(df) < 10L || sum(df$.y == 1L) < 3L || sum(df$.y == 0L) < 3L) {
  fail("Need >= 10 complete records with >= 3 cases and >= 3 controls.")
}

wilson_ci <- function(k, n) {
  if (n <= 0L) return(c(NA_real_, NA_real_))
  p <- k / n
  z <- 1.959964
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n) / denom
  c(max(0, center - half), min(1, center + half))
}

roc_objs <- list()
metric_rows <- list()
roc_plot_rows <- list()
pr_plot_rows <- list()
n_boot <- max(50L, min(5000L, as.integer(opts$n_bootstrap)))
warnings_out <- character(0)

if (is.na(opts$threshold)) {
  warnings_out <- c(warnings_out, "No pre-specified --threshold supplied; operating cutoff selected via Youden's J (resubstitution optimism applies).")
}

for (pr in opts$predictors) {
  scores <- df[[pr]]
  roc_obj <- pROC::roc(response = df$.y, predictor = scores, quiet = TRUE, direction = "<")
  roc_objs[[pr]] <- roc_obj
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj, method = "delong"))

  # PR-AUC via PRROC + stratified bootstrap 95% CI
  pr_obj <- PRROC::pr.curve(scores.class0 = scores[df$.y == 1L], scores.class1 = scores[df$.y == 0L], curve = TRUE)
  pr_auc <- as.numeric(pr_obj$auc.integral)
  pos_idx <- which(df$.y == 1L)
  neg_idx <- which(df$.y == 0L)
  boot_pr <- replicate(n_boot, {
    s1 <- scores[sample(pos_idx, length(pos_idx), replace = TRUE)]
    s0 <- scores[sample(neg_idx, length(neg_idx), replace = TRUE)]
    PRROC::pr.curve(scores.class0 = s1, scores.class1 = s0, curve = FALSE)$auc.integral
  })
  pr_ci <- stats::quantile(boot_pr, probs = c(0.025, 0.975), na.rm = TRUE)

  # Operating threshold
  if (is.finite(opts$threshold)) {
    thr <- opts$threshold
    thr_rule <- "prespecified"
  } else {
    best <- pROC::coords(roc_obj, "best", best.method = "youden", ret = "threshold", transpose = FALSE)
    thr <- as.numeric(best$threshold[[1L]])
    thr_rule <- "youden_j"
  }
  pred_pos <- scores >= thr
  tp <- sum(pred_pos & df$.y == 1L)
  fn <- sum(!pred_pos & df$.y == 1L)
  tn <- sum(!pred_pos & df$.y == 0L)
  fp <- sum(pred_pos & df$.y == 0L)
  sens <- tp / max(1L, tp + fn)
  spec <- tn / max(1L, tn + fp)
  ppv <- tp / max(1L, tp + fp)
  npv <- tn / max(1L, tn + fn)
  sens_ci <- wilson_ci(tp, tp + fn)
  spec_ci <- wilson_ci(tn, tn + fp)
  lr_pos <- if (spec < 1) sens / (1 - spec) else Inf
  lr_neg <- if (spec > 0) (1 - sens) / spec else Inf

  metric_rows[[length(metric_rows) + 1L]] <- data.frame(
    predictor = pr,
    n = nrow(df),
    n_cases = sum(df$.y == 1L),
    n_controls = sum(df$.y == 0L),
    roc_auc = round(auc_ci[[2L]], 4),
    roc_ci_low = round(auc_ci[[1L]], 4),
    roc_ci_high = round(auc_ci[[3L]], 4),
    pr_auc = round(pr_auc, 4),
    pr_ci_low = round(as.numeric(pr_ci[[1L]]), 4),
    pr_ci_high = round(as.numeric(pr_ci[[2L]]), 4),
    threshold_rule = thr_rule,
    threshold = signif(thr, 5),
    sensitivity = round(sens, 4),
    sens_ci_low = round(sens_ci[[1L]], 4),
    sens_ci_high = round(sens_ci[[2L]], 4),
    specificity = round(spec, 4),
    spec_ci_low = round(spec_ci[[1L]], 4),
    spec_ci_high = round(spec_ci[[2L]], 4),
    ppv = round(ppv, 4),
    npv = round(npv, 4),
    lr_plus = if (is.finite(lr_pos)) round(lr_pos, 3) else NA_real_,
    lr_minus = if (is.finite(lr_neg)) round(lr_neg, 3) else NA_real_,
    stringsAsFactors = FALSE
  )

  roc_plot_rows[[length(roc_plot_rows) + 1L]] <- data.frame(
    predictor = paste0(pr, " (AUC=", sprintf("%.3f", auc_ci[[2L]]), ")"),
    fpr = rev(1 - roc_obj$specificities),
    tpr = rev(roc_obj$sensitivities),
    stringsAsFactors = FALSE
  )
  pr_plot_rows[[length(pr_plot_rows) + 1L]] <- data.frame(
    predictor = paste0(pr, " (AP=", sprintf("%.3f", pr_auc), ")"),
    recall = pr_obj$curve[, 1L],
    precision = pr_obj$curve[, 2L],
    stringsAsFactors = FALSE
  )
}

metrics_df <- do.call(rbind, metric_rows)
metrics_tsv <- file.path(opts$output_dir, "diagnostic_metrics.tsv")
write_tsv(metrics_df, metrics_tsv)

# Paired DeLong comparisons vs first predictor
delong_df <- NULL
delong_tsv <- NULL
if (length(opts$predictors) > 1L) {
  ref_p <- opts$predictors[[1L]]
  dl_rows <- lapply(opts$predictors[-1L], function(pr) {
    tst <- pROC::roc.test(roc_objs[[ref_p]], roc_objs[[pr]], method = "delong", paired = TRUE)
    data.frame(
      reference = ref_p,
      comparator = pr,
      auc_ref = round(as.numeric(pROC::auc(roc_objs[[ref_p]])), 4),
      auc_comp = round(as.numeric(pROC::auc(roc_objs[[pr]])), 4),
      delta_auc = round(as.numeric(pROC::auc(roc_objs[[pr]])) - as.numeric(pROC::auc(roc_objs[[ref_p]])), 4),
      delong_z = round(as.numeric(tst$statistic), 4),
      pvalue = signif(as.numeric(tst$p.value), 4),
      stringsAsFactors = FALSE
    )
  })
  delong_df <- do.call(rbind, dl_rows)
  delong_df$fdr <- signif(stats::p.adjust(delong_df$pvalue, method = "BH"), 4)
  delong_tsv <- file.path(opts$output_dir, "delong_comparisons.tsv")
  write_tsv(delong_df, delong_tsv)
}

# Dual-panel ROC + PR plot
pal <- phi_palette(length(opts$predictors), "Prism")
p_roc <- ggplot2::ggplot(do.call(rbind, roc_plot_rows), ggplot2::aes(x = fpr, y = tpr, color = predictor)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94a3b8") +
  ggplot2::geom_path(linewidth = 1.05) +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::labs(title = "ROC Curve (DeLong)", x = "1 - Specificity", y = "Sensitivity", color = NULL) +
  theme_phi(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")

prev <- mean(df$.y == 1L)
p_pr <- ggplot2::ggplot(do.call(rbind, pr_plot_rows), ggplot2::aes(x = recall, y = precision, color = predictor)) +
  ggplot2::geom_hline(yintercept = prev, linetype = "dashed", color = "#94a3b8") +
  ggplot2::geom_path(linewidth = 1.05) +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::labs(title = "Precision-Recall Curve", x = "Recall (Sensitivity)", y = "Precision (PPV)", color = NULL) +
  theme_phi(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "diagnostic_roc_pr.png")
save_ggplot(p_roc + p_pr, fig_path, width = 11.4, height = 5.6)

art <- write_artifact(metrics_tsv, "clin_diagnostic_roc", "Diagnostic ROC & PR Metrics", inputs = opts$clinical)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  outcome_col = opts$outcome_col,
  positive_label = bin_res$positive,
  n_complete = nrow(df),
  prevalence = round(prev, 4),
  metrics_tsv = normalizePath(metrics_tsv, mustWork = FALSE),
  delong_tsv = if (!is.null(delong_tsv)) normalizePath(delong_tsv, mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art),
  warnings = as.list(warnings_out)
))
