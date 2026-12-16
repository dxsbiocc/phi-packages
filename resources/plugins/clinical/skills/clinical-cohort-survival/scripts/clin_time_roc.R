#!/usr/bin/env Rscript
# clin_time_roc.R — IPCW Time-Dependent ROC & AUC powered by timeROC::timeROC
# at clinical landmark horizons with asymptotic 95% CIs and paired marker comparison.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("survival")
suppressPackageStartupMessages(library(survival))
require_pkg("timeROC")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE),
  list(flag = "--event_col", dest = "event_col", type = "character", required = TRUE),
  list(flag = "--score_col", dest = "score_col", type = "character", required = TRUE),
  list(flag = "--compare_scores", dest = "compare_scores", type = "character", multi = TRUE, default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--matrix", dest = "matrix", type = "character", default = NULL),
  list(flag = "--times", dest = "times", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--time_label", dest = "time_label", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "IPCW time-dependent ROC and AUC at survival horizons via timeROC")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
all_scores <- unique(c(opts$score_col, opts$compare_scores))
df <- join_molecular_features(df, opts$matrix, all_scores, sample_col = opts$sample_col)

for (req_c in c(opts$time_col, opts$event_col, all_scores)) {
  if (!(req_c %in% colnames(df))) fail(paste0("Column '", req_c, "' not found."))
}

df$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
df$.event <- normalize_event(df[[opts$event_col]])
for (sc in all_scores) df[[sc]] <- suppressWarnings(as.numeric(df[[sc]]))

keep <- !is.na(df$.time) & is.finite(df$.time) & df$.time > 0 & !is.na(df$.event) &
  stats::complete.cases(df[, all_scores, drop = FALSE])
df <- df[keep, , drop = FALSE]
if (nrow(df) < 15L || sum(df$.event == 1L) < 5L) {
  fail(paste0("Insufficient valid subjects for timeROC (n=", nrow(df), ", events=", sum(df$.event == 1L), ")."))
}

horizons <- sort(unique(suppressWarnings(as.numeric(opts$times))))
horizons <- horizons[is.finite(horizons) & horizons > 0]
if (length(horizons) == 0L) fail("Provide at least one positive numeric landmark time via --times.")

# Run timeROC for each score
roc_fits <- list()
summary_rows <- list()
curve_rows <- list()
t_lbl <- if (!is.null(opts$time_label) && nzchar(opts$time_label)) opts$time_label else infer_time_unit(df$.time)

for (sc in all_scores) {
  tr <- timeROC::timeROC(
    T = df$.time,
    delta = df$.event,
    marker = df[[sc]],
    cause = 1L,
    weighting = "marginal",
    times = horizons,
    iid = TRUE
  )
  roc_fits[[sc]] <- tr
  ci_mat <- tryCatch(stats::confint(tr)$CI_AUC / 100, error = function(e) NULL)

  for (j in seq_along(horizons)) {
    ht <- horizons[[j]]
    auc_v <- as.numeric(tr$AUC[[j]])
    lo <- if (!is.null(ci_mat) && j <= nrow(ci_mat)) as.numeric(ci_mat[j, 1L]) else NA_real_
    hi <- if (!is.null(ci_mat) && j <= nrow(ci_mat)) as.numeric(ci_mat[j, 2L]) else NA_real_
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      score = sc,
      time = ht,
      auc = round(auc_v, 4),
      ci_low = if (is.finite(lo)) round(lo, 4) else NA_real_,
      ci_high = if (is.finite(hi)) round(hi, 4) else NA_real_,
      n_cases = as.integer(tr$Stats[j, grep("^case", colnames(tr$Stats), ignore.case = TRUE)[[1L]]]),
      n_survivors = as.integer(tr$Stats[j, grep("^surviv", colnames(tr$Stats), ignore.case = TRUE)[[1L]]]),
      n_censored = as.integer(tr$Stats[j, grep("^censor", colnames(tr$Stats), ignore.case = TRUE)[[1L]]]),
      stringsAsFactors = FALSE
    )
    if (sc == opts$score_col) {
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        horizon = paste0("t=", ht, " ", t_lbl, " (AUC=", sprintf("%.3f", auc_v), ")"),
        fpr = as.numeric(tr$FP[, j]),
        tpr = as.numeric(tr$TP[, j]),
        stringsAsFactors = FALSE
      )
    }
  }
}

sum_df <- do.call(rbind, summary_rows)
sum_tsv <- file.path(opts$output_dir, "time_roc_auc.tsv")
write_tsv(sum_df, sum_tsv)

# Paired comparison vs primary score_col if compare_scores provided
comp_df <- NULL
if (length(all_scores) > 1L) {
  comp_rows <- list()
  for (sc in setdiff(all_scores, opts$score_col)) {
    cmp <- tryCatch(timeROC::compare(roc_fits[[opts$score_col]], roc_fits[[sc]], adjusted = TRUE), error = function(e) NULL)
    if (!is.null(cmp)) {
      for (j in seq_along(horizons)) {
        comp_rows[[length(comp_rows) + 1L]] <- data.frame(
          reference_score = opts$score_col,
          comparator_score = sc,
          time = horizons[[j]],
          auc_ref = round(as.numeric(roc_fits[[opts$score_col]]$AUC[[j]]), 4),
          auc_comp = round(as.numeric(roc_fits[[sc]]$AUC[[j]]), 4),
          pvalue = signif(as.numeric(cmp$p_values_AUC[[j]]), 4),
          pvalue_adjusted = signif(as.numeric(cmp$p_values_AUC_adj[[j]]), 4),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(comp_rows) > 0L) {
    comp_df <- do.call(rbind, comp_rows)
    write_tsv(comp_df, file.path(opts$output_dir, "time_roc_comparisons.tsv"))
  }
}

# Plot multi-horizon time-dependent ROC for primary score
cur_df <- do.call(rbind, curve_rows)
pal <- phi_palette(length(horizons), "Prism")
p <- ggplot2::ggplot(cur_df, ggplot2::aes(x = fpr, y = tpr, color = horizon)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#94a3b8", linewidth = 0.8) +
  ggplot2::geom_path(linewidth = 1.1) +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::labs(
    title = paste0("Time-Dependent ROC (IPCW): ", opts$score_col),
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)",
    color = "Horizon"
  ) +
  theme_phi(base_size = 11) +
  ggplot2::theme(legend.position = c(0.66, 0.22), legend.background = ggplot2::element_rect(fill = "white", color = "#cbd5e1"))

fig_path <- file.path(opts$output_dir, "time_roc.png")
save_ggplot(p, fig_path, width = 6.8, height = 6.4)

art <- write_artifact(sum_tsv, "clin_time_roc", "Time-Dependent ROC AUC Summary", inputs = opts$clinical,
                      parameters = list(score_col = opts$score_col, times = horizons))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  score_col = opts$score_col,
  n_valid = nrow(df),
  n_events = sum(df$.event == 1L),
  horizons = as.list(horizons),
  time_roc_tsv = normalizePath(sum_tsv, mustWork = FALSE),
  comparisons_tsv = if (!is.null(comp_df)) normalizePath(file.path(opts$output_dir, "time_roc_comparisons.tsv"), mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
