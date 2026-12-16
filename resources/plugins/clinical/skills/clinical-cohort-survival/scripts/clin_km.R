#!/usr/bin/env Rscript
# clin_km.R — Kaplan-Meier survival analysis using survival::survfit + survdiff
# and publication-grade KM curve + Number-at-Risk table via survminer::ggsurvplot.
# Supports categorical group_col or continuous biomarker_col (median/tertile/quartile/
# maxstat optimal cutpoint/explicit numeric threshold) + optional molecular matrix join.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("survival")
require_pkg("survminer")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE),
  list(flag = "--event_col", dest = "event_col", type = "character", required = TRUE),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--biomarker_col", dest = "biomarker_col", type = "character", default = NULL),
  list(flag = "--matrix", dest = "matrix", type = "character", default = NULL),
  list(flag = "--cutoff", dest = "cutoff", type = "character", default = "median"),
  list(flag = "--landmarks", dest = "landmarks", type = "character", multi = TRUE, default = NULL),
  list(flag = "--time_label", dest = "time_label", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Kaplan-Meier survival analysis with log-rank test and aligned risk table")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
if (!(opts$time_col %in% colnames(df))) fail(paste0("time_col '", opts$time_col, "' not found."))
if (!(opts$event_col %in% colnames(df))) fail(paste0("event_col '", opts$event_col, "' not found."))

has_group <- !is.null(opts$group_col) && nzchar(opts$group_col)
has_bio <- !is.null(opts$biomarker_col) && nzchar(opts$biomarker_col)
if (!has_group && !has_bio) fail("Provide either --group_col or --biomarker_col.")

if (has_bio) {
  df <- join_molecular_features(df, opts$matrix, opts$biomarker_col, sample_col = opts$sample_col)
}

df$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
df$.event <- normalize_event(df[[opts$event_col]])
df <- df[!is.na(df$.time) & is.finite(df$.time) & df$.time > 0 & !is.na(df$.event), , drop = FALSE]

warnings_out <- character(0)
cutoff_used <- NULL
strata_label <- NULL

if (has_group) {
  if (!(opts$group_col %in% colnames(df))) fail(paste0("group_col '", opts$group_col, "' not found."))
  df <- df[!is.na(df[[opts$group_col]]) & nzchar(trimws(as.character(df[[opts$group_col]]))), , drop = FALSE]
  df$.strata <- as.factor(trimws(as.character(df[[opts$group_col]])))
  strata_label <- opts$group_col
} else {
  bio <- suppressWarnings(as.numeric(df[[opts$biomarker_col]]))
  df <- df[is.finite(bio), , drop = FALSE]
  bio <- suppressWarnings(as.numeric(df[[opts$biomarker_col]]))
  cut_arg <- tolower(trimws(opts$cutoff))
  strata_label <- opts$biomarker_col
  if (cut_arg == "median") {
    thr <- stats::median(bio, na.rm = TRUE)
    df$.strata <- factor(ifelse(bio >= thr, "High", "Low"), levels = c("Low", "High"))
    cutoff_used <- list(rule = "median", value = thr)
  } else if (cut_arg == "tertile") {
    qs <- stats::quantile(bio, probs = c(1/3, 2/3), na.rm = TRUE)
    df$.strata <- cut(bio, breaks = c(-Inf, qs[[1L]], qs[[2L]], Inf), labels = c("Low", "Mid", "High"), include.lowest = TRUE)
    cutoff_used <- list(rule = "tertile", values = unname(as.numeric(qs)))
  } else if (cut_arg == "quartile") {
    qs <- stats::quantile(bio, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
    df$.strata <- cut(bio, breaks = c(-Inf, qs[[1L]], qs[[2L]], qs[[3L]], Inf), labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
    cutoff_used <- list(rule = "quartile", values = unname(as.numeric(qs)))
  } else if (cut_arg == "maxstat") {
    # Maximally selected rank statistics (survminer::surv_cutpoint)
    tmp_cp <- data.frame(time = df$.time, event = df$.event, bio = bio)
    cp <- survminer::surv_cutpoint(tmp_cp, time = "time", event = "event", variables = "bio", minprop = 0.15)
    thr <- as.numeric(cp$cutpoint$cutpoint[[1L]])
    df$.strata <- factor(ifelse(bio >= thr, "High", "Low"), levels = c("Low", "High"))
    cutoff_used <- list(rule = "maxstat", value = thr)
    warnings_out <- c(warnings_out, "maxstat optimal cutpoint is data-driven; report log-rank p-value with optimism/multiple-testing caveat and validate externally.")
  } else {
    thr <- suppressWarnings(as.numeric(opts$cutoff))
    if (!is.finite(thr)) fail(paste0("Invalid --cutoff '", opts$cutoff, "'. Use median, tertile, quartile, maxstat, or a numeric value."))
    df$.strata <- factor(ifelse(bio >= thr, paste0(">=", thr), paste0("<", thr)))
    cutoff_used <- list(rule = "explicit", value = thr)
  }
}

if (nrow(df) < 6L || nlevels(droplevels(df$.strata)) < 2L) {
  fail("Need at least 2 non-empty strata with >= 6 total valid subjects for Kaplan-Meier analysis.")
}
df$.strata <- droplevels(df$.strata)

fit <- survival::survfit(survival::Surv(.time, .event) ~ .strata, data = df, conf.type = "log-log")
lr <- survival::survdiff(survival::Surv(.time, .event) ~ .strata, data = df)
lr_df <- length(lr$n) - 1L
lr_p <- stats::pchisq(lr$chisq, df = lr_df, lower.tail = FALSE)

# Summary table per stratum
sum_mat <- summary(fit)$table
if (is.null(dim(sum_mat))) sum_mat <- matrix(sum_mat, nrow = 1L, dimnames = list(levels(df$.strata)[[1L]], names(sum_mat)))
summary_df <- data.frame(
  stratum = sub("^\\.strata=", "", rownames(sum_mat)),
  n = as.integer(sum_mat[, "records"]),
  events = as.integer(sum_mat[, "events"]),
  median_survival = as.numeric(sum_mat[, "median"]),
  median_ci_low = as.numeric(sum_mat[, "0.95LCL"]),
  median_ci_high = as.numeric(sum_mat[, "0.95UCL"]),
  stringsAsFactors = FALSE
)

# Optional landmark survival probabilities
lm_times <- suppressWarnings(as.numeric(opts$landmarks))
lm_times <- sort(unique(lm_times[is.finite(lm_times) & lm_times > 0]))
if (length(lm_times) > 0L) {
  for (lt in lm_times) {
    s_lm <- summary(fit, times = lt, extend = TRUE)
    st_names <- sub("^\\.strata=", "", as.character(s_lm$strata))
    col_est <- paste0("surv_t", lt)
    col_ci <- paste0("surv_t", lt, "_95ci")
    est_map <- setNames(round(s_lm$surv, 4), st_names)
    ci_map <- setNames(sprintf("%.3f-%.3f", s_lm$lower, s_lm$upper), st_names)
    summary_df[[col_est]] <- unname(est_map[summary_df$stratum])
    summary_df[[col_ci]] <- unname(ci_map[summary_df$stratum])
  }
}

# Full step-curve export
curves_df <- data.frame(
  stratum = sub("^\\.strata=", "", as.character(rep(names(fit$strata), fit$strata))),
  time = fit$time,
  n_risk = fit$n.risk,
  n_event = fit$n.event,
  n_censor = fit$n.censor,
  surv = round(fit$surv, 5),
  ci_low = round(fit$lower, 5),
  ci_high = round(fit$upper, 5),
  stringsAsFactors = FALSE
)

sum_tsv <- file.path(opts$output_dir, "km_summary.tsv")
cur_tsv <- file.path(opts$output_dir, "km_curves.tsv")
write_tsv(summary_df, sum_tsv)
write_tsv(curves_df, cur_tsv)

# Publication-grade KM plot + aligned risk table
t_lbl <- if (!is.null(opts$time_label) && nzchar(opts$time_label)) opts$time_label else infer_time_unit(df$.time)
pal <- phi_palette(nlevels(df$.strata), "Prism")
gp <- survminer::ggsurvplot(
  fit,
  data = df,
  palette = pal,
  conf.int = TRUE,
  conf.int.alpha = 0.16,
  pval = TRUE,
  pval.method = TRUE,
  risk.table = TRUE,
  risk.table.height = 0.28,
  risk.table.y.text.col = TRUE,
  risk.table.y.text = TRUE,
  legend.title = strata_label,
  legend.labs = levels(df$.strata),
  xlab = paste0("Time (", t_lbl, ")"),
  ylab = "Survival Probability",
  title = paste0("Kaplan-Meier Survival by ", strata_label),
  ggtheme = theme_phi(base_size = 11)
)

fig_path <- file.path(opts$output_dir, "km_curve.png")
open_png_device(fig_path, width = 8.0, height = 6.8, res = 300)
km_rendered <- tryCatch({
  print(gp, newpage = FALSE)
  TRUE
}, error = function(e) {
  # Fallback for ggplot2 >= 4.0 + survminer ribbon aesthetic incompatibility
  p_fb <- ggplot2::ggplot(curves_df, ggplot2::aes(x = time, y = surv, color = stratum, fill = stratum)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), alpha = 0.16, color = NA) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::scale_color_manual(values = pal, name = strata_label) +
    ggplot2::scale_fill_manual(values = pal, name = strata_label) +
    ggplot2::labs(
      x = paste0("Time (", t_lbl, ")"),
      y = "Survival Probability",
      title = paste0("Kaplan-Meier Survival by ", strata_label)
    ) +
    theme_phi(base_size = 11)
  print(p_fb)
  FALSE
})
grDevices::dev.off()

art1 <- write_artifact(sum_tsv, "clin_km", "Kaplan-Meier Summary Table", inputs = opts$clinical,
                       parameters = list(strata = strata_label, cutoff = cutoff_used),
                       shape = list(rows = nrow(summary_df), cols = ncol(summary_df)))
art2 <- write_artifact(fig_path, "clin_km", "Kaplan-Meier Survival Curve with Risk Table", inputs = opts$clinical)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  strata_label = strata_label,
  cutoff_used = cutoff_used,
  n_valid = nrow(df),
  n_events = sum(df$.event == 1L),
  logrank_chisq = round(as.numeric(lr$chisq), 4),
  logrank_df = lr_df,
  logrank_pvalue = signif(lr_p, 4),
  summary_tsv = normalizePath(sum_tsv, mustWork = FALSE),
  curves_tsv = normalizePath(cur_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2),
  warnings = as.list(warnings_out)
))
