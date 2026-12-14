#!/usr/bin/env Rscript
# clin_cox.R — Univariable & multivariable Cox Proportional-Hazards regression
# powered by survival::coxph (Efron ties), Harrell's C-index, Schoenfeld PH assumption
# test (survival::cox.zph), EPV check, BH-FDR screening, and HR forest plot.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("survival")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE),
  list(flag = "--event_col", dest = "event_col", type = "character", required = TRUE),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--matrix", dest = "matrix", type = "character", default = NULL),
  list(flag = "--mode", dest = "mode", type = "character", default = "both"),
  list(flag = "--standardize_continuous", dest = "standardize_continuous", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Univariable and multivariable Cox PH regression with Schoenfeld PH diagnostics")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
if (!(opts$mode %in% c("both", "univariable", "multivariable"))) {
  fail("--mode must be one of: both, univariable, multivariable")
}

df <- read_clinical_table(opts$clinical)
if (!(opts$time_col %in% colnames(df))) fail(paste0("time_col '", opts$time_col, "' not found."))
if (!(opts$event_col %in% colnames(df))) fail(paste0("event_col '", opts$event_col, "' not found."))

df <- join_molecular_features(df, opts$matrix, opts$covariates, sample_col = opts$sample_col)
missing_covs <- setdiff(opts$covariates, colnames(df))
if (length(missing_covs) > 0L) fail(paste0("Covariates not found: ", paste(missing_covs, collapse = ", ")))

df$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
df$.event <- normalize_event(df[[opts$event_col]])
df <- df[!is.na(df$.time) & is.finite(df$.time) & df$.time > 0 & !is.na(df$.event), , drop = FALSE]

# Type-coerce covariates cleanly
for (cv in opts$covariates) {
  num_v <- suppressWarnings(as.numeric(df[[cv]]))
  n_non_na <- sum(!is.na(df[[cv]]) & nzchar(trimws(as.character(df[[cv]]))))
  if (sum(!is.na(num_v)) >= 0.85 * max(1L, n_non_na) && length(unique(num_v[!is.na(num_v)])) > 2L) {
    if (opts$standardize_continuous) {
      sd_v <- stats::sd(num_v, na.rm = TRUE)
      df[[cv]] <- if (is.finite(sd_v) && sd_v > 0) (num_v - mean(num_v, na.rm = TRUE)) / sd_v else num_v
    } else {
      df[[cv]] <- num_v
    }
  } else {
    df[[cv]] <- as.factor(trimws(as.character(df[[cv]])))
  }
}

extract_cox_rows <- function(fit, model_label) {
  sm <- summary(fit)
  coefs <- sm$coefficients
  ci <- sm$conf.int
  zph_p <- tryCatch({
    zp <- survival::cox.zph(fit)$table
    setNames(as.numeric(zp[, "p"]), rownames(zp))
  }, error = function(e) NULL)
  data.frame(
    model = model_label,
    term = rownames(coefs),
    coef = round(coefs[, "coef"], 5),
    se = round(coefs[, "se(coef)"], 5),
    hr = round(ci[, "exp(coef)"], 4),
    ci_low = round(ci[, "lower .95"], 4),
    ci_high = round(ci[, "upper .95"], 4),
    z = round(coefs[, "z"], 4),
    pvalue = signif(coefs[, "Pr(>|z|)"], 4),
    c_index = round(unname(sm$concordance[["C"]]), 4),
    c_index_se = round(unname(sm$concordance[["se(C)"]]), 4),
    n = fit$n,
    events = fit$nevent,
    ph_global_p = if (!is.null(zph_p) && "GLOBAL" %in% names(zph_p)) signif(zph_p[["GLOBAL"]], 4) else NA_real_,
    stringsAsFactors = FALSE
  )
}

warnings_out <- character(0)
uni_df <- NULL
multi_df <- NULL
multi_meta <- NULL

if (opts$mode %in% c("both", "univariable")) {
  uni_list <- lapply(opts$covariates, function(cv) {
    sub <- df[!is.na(df[[cv]]), c(".time", ".event", cv), drop = FALSE]
    if (nrow(sub) < 6L || sum(sub$.event == 1L) < 3L) return(NULL)
    fml <- stats::as.formula(paste0("survival::Surv(.time, .event) ~ `", cv, "`"))
    fit <- tryCatch(survival::coxph(fml, data = sub, ties = "efron"), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    extract_cox_rows(fit, "univariable")
  })
  uni_list <- Filter(Negate(is.null), uni_list)
  if (length(uni_list) > 0L) {
    uni_df <- do.call(rbind, uni_list)
    uni_df$fdr <- signif(stats::p.adjust(uni_df$pvalue, method = "BH"), 4)
    write_tsv(uni_df, file.path(opts$output_dir, "cox_univariable.tsv"))
  }
}

if (opts$mode %in% c("both", "multivariable")) {
  sub_m <- df[stats::complete.cases(df[, c(".time", ".event", opts$covariates), drop = FALSE]), , drop = FALSE]
  if (nrow(sub_m) < 10L || sum(sub_m$.event == 1L) < 5L) {
    fail(paste0("Insufficient complete cases for multivariable Cox (n=", nrow(sub_m), ", events=", sum(sub_m$.event == 1L), ")."))
  }
  rhs <- paste(paste0("`", opts$covariates, "`"), collapse = " + ")
  fml_m <- stats::as.formula(paste0("survival::Surv(.time, .event) ~ ", rhs))
  fit_m <- survival::coxph(fml_m, data = sub_m, ties = "efron")
  multi_df <- extract_cox_rows(fit_m, "multivariable")
  write_tsv(multi_df, file.path(opts$output_dir, "cox_multivariable.tsv"))

  n_df <- nrow(multi_df)
  epv <- round(fit_m$nevent / max(1L, n_df), 2)
  if (epv < 10) {
    warnings_out <- c(warnings_out, paste0("Low EPV (", epv, " events per predictor df < 10); multivariable Cox estimates may overfit."))
  }
  ph_g <- multi_df$ph_global_p[[1L]]
  if (is.finite(ph_g) && ph_g < 0.05) {
    warnings_out <- c(warnings_out, paste0("Global Schoenfeld PH test violated (p=", ph_g, " < 0.05); consider stratified Cox or time-varying effects."))
  }
  multi_meta <- list(
    n = fit_m$n,
    events = fit_m$nevent,
    predictor_df = n_df,
    epv = epv,
    c_index = multi_df$c_index[[1L]],
    c_index_se = multi_df$c_index_se[[1L]],
    ph_global_pvalue = ph_g
  )
}

# Forest plot (prefer multivariable if available, else univariable)
plot_df <- if (!is.null(multi_df) && nrow(multi_df) > 0L) multi_df else uni_df
figures <- character(0)
if (!is.null(plot_df) && nrow(plot_df) > 0L) {
  plot_df$label <- sprintf("HR %.2f (%.2f-%.2f), p=%s", plot_df$hr, plot_df$ci_low, plot_df$ci_high, formatC(plot_df$pvalue, format = "g", digits = 3))
  plot_df$sig <- ifelse(plot_df$pvalue < 0.05 & plot_df$hr > 1, "Risk (HR>1, p<0.05)",
                 ifelse(plot_df$pvalue < 0.05 & plot_df$hr < 1, "Protective (HR<1, p<0.05)", "NS"))
  plot_df$term <- factor(plot_df$term, levels = rev(unique(plot_df$term)))

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = hr, y = term, color = sig)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "#475569", linewidth = 0.8) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0.22, linewidth = 0.9) +
    ggplot2::geom_point(size = 3.2) +
    ggplot2::geom_text(ggplot2::aes(x = max(ci_high, na.rm = TRUE) * 1.12, label = label), hjust = 0, size = 3.1, color = "#0f172a", show.legend = FALSE) +
    ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.08, 0.55))) +
    ggplot2::scale_color_manual(values = c("Risk (HR>1, p<0.05)" = "#cc503e", "Protective (HR<1, p<0.05)" = "#1d6996", "NS" = "#64748b")) +
    ggplot2::labs(
      title = paste0("Cox Proportional-Hazards Forest Plot (", unique(plot_df$model)[[1L]], ")"),
      subtitle = if (!is.null(multi_meta)) paste0("C-index = ", multi_meta$c_index, " | EPV = ", multi_meta$epv, " | Schoenfeld global p = ", multi_meta$ph_global_pvalue) else NULL,
      x = "Hazard Ratio (log scale, 95% CI)", y = NULL, color = NULL
    ) +
    theme_phi(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")

  fig_path <- file.path(opts$output_dir, "cox_forest.png")
  save_ggplot(p, fig_path, width = 9.2, height = max(4.2, 0.48 * nrow(plot_df) + 2.0))
  figures <- c(figures, fig_path)
}

arts <- list()
if (!is.null(multi_df)) arts <- c(arts, list(write_artifact(file.path(opts$output_dir, "cox_multivariable.tsv"), "clin_cox", "Multivariable Cox PH Results", inputs = opts$clinical)))
if (!is.null(uni_df)) arts <- c(arts, list(write_artifact(file.path(opts$output_dir, "cox_univariable.tsv"), "clin_cox", "Univariable Cox PH Results", inputs = opts$clinical)))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  mode = opts$mode,
  standardize_continuous = opts$standardize_continuous,
  multivariable_summary = multi_meta,
  univariable_tsv = if (!is.null(uni_df)) normalizePath(file.path(opts$output_dir, "cox_univariable.tsv"), mustWork = FALSE) else NULL,
  multivariable_tsv = if (!is.null(multi_df)) normalizePath(file.path(opts$output_dir, "cox_multivariable.tsv"), mustWork = FALSE) else NULL,
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = arts,
  warnings = as.list(warnings_out)
))
