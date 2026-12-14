#!/usr/bin/env Rscript
# clin_subgroup_interaction.R — Stratified subgroup effect estimation & formal
# multiplicative treatment-by-subgroup interaction test (LRT P for interaction)
# with BH-FDR across Cox PH, Logistic, and Linear models + NEJM-style forest plot.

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
  list(flag = "--exposure_col", dest = "exposure_col", type = "character", required = TRUE),
  list(flag = "--subgroups", dest = "subgroups", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE),
  list(flag = "--model_type", dest = "model_type", type = "character", default = "auto"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = NULL),
  list(flag = "--adjust_covariates", dest = "adjust_covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--exposed_label", dest = "exposed_label", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Stratified subgroup analysis and formal LRT P-for-interaction forest plot")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
for (req_c in c(opts$exposure_col, opts$outcome_col, opts$subgroups, opts$adjust_covariates)) {
  if (!(req_c %in% colnames(df))) fail(paste0("Column '", req_c, "' not found."))
}

mtype <- tolower(trimws(opts$model_type))
if (mtype == "auto") {
  if (!is.null(opts$time_col) && nzchar(opts$time_col)) mtype <- "cox"
  else if (length(unique(df[[opts$outcome_col]][!is.na(df[[opts$outcome_col]])])) == 2L) mtype <- "logistic"
  else mtype <- "linear"
}
if (!(mtype %in% c("cox", "logistic", "linear"))) fail("--model_type must be auto, cox, logistic, or linear.")

# Encode exposure (binary if 2 levels or exposed_label given, else numeric)
u_exp <- unique(df[[opts$exposure_col]][!is.na(df[[opts$exposure_col]]) & nzchar(trimws(as.character(df[[opts$exposure_col]])))])
if (length(u_exp) == 2L || (!is.null(opts$exposed_label) && nzchar(opts$exposed_label))) {
  df$.exp <- normalize_binary(df[[opts$exposure_col]], opts$exposed_label)$y
} else {
  df$.exp <- suppressWarnings(as.numeric(df[[opts$exposure_col]]))
}

if (mtype == "cox") {
  if (is.null(opts$time_col) || !(opts$time_col %in% colnames(df))) fail("--time_col is required for Cox subgroup analysis.")
  df$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
  df$.event <- normalize_event(df[[opts$outcome_col]])
  df <- df[is.finite(df$.exp) & is.finite(df$.time) & df$.time > 0 & !is.na(df$.event), , drop = FALSE]
  metric_name <- "HR"
  null_val <- 1.0
} else if (mtype == "logistic") {
  df$.y <- normalize_binary(df[[opts$outcome_col]])$y
  df <- df[is.finite(df$.exp) & !is.na(df$.y), , drop = FALSE]
  metric_name <- "OR"
  null_val <- 1.0
} else {
  df$.y <- suppressWarnings(as.numeric(df[[opts$outcome_col]]))
  df <- df[is.finite(df$.exp) & is.finite(df$.y), , drop = FALSE]
  metric_name <- "Beta"
  null_val <- 0.0
}

adj_safe <- character(0)
if (length(opts$adjust_covariates) > 0L) {
  adj_safe <- make.names(opts$adjust_covariates, unique = TRUE)
  for (i in seq_along(opts$adjust_covariates)) {
    v <- df[[opts$adjust_covariates[[i]]]]
    nv <- suppressWarnings(as.numeric(v))
    df[[adj_safe[[i]]]] <- if (sum(!is.na(nv)) >= 0.85 * max(1L, sum(!is.na(v))) && length(unique(nv[!is.na(nv)])) > 3L) nv else as.factor(trimws(as.character(v)))
  }
}

fit_stratum <- function(sub_df) {
  rhs <- paste(c(".exp", adj_safe), collapse = " + ")
  tryCatch({
    if (mtype == "cox") {
      fit <- survival::coxph(stats::as.formula(paste0("survival::Surv(.time, .event) ~ ", rhs)), data = sub_df, ties = "efron")
      sm <- summary(fit)
      list(est = sm$conf.int[".exp", "exp(coef)"], lo = sm$conf.int[".exp", "lower .95"], hi = sm$conf.int[".exp", "upper .95"], p = sm$coefficients[".exp", "Pr(>|z|)"], events = fit$nevent)
    } else if (mtype == "logistic") {
      fit <- stats::glm(stats::as.formula(paste0(".y ~ ", rhs)), data = sub_df, family = stats::binomial())
      sm <- summary(fit)$coefficients
      b <- sm[".exp", "Estimate"]; se <- sm[".exp", "Std. Error"]
      list(est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = sm[".exp", "Pr(>|z|)"], events = sum(sub_df$.y == 1L))
    } else {
      fit <- stats::lm(stats::as.formula(paste0(".y ~ ", rhs)), data = sub_df)
      sm <- summary(fit)$coefficients
      b <- sm[".exp", "Estimate"]; se <- sm[".exp", "Std. Error"]
      list(est = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = sm[".exp", "Pr(>|t|)"], events = NA_integer_)
    }
  }, error = function(e) NULL)
}

rows <- list()
# Overall effect row
ov <- fit_stratum(df)
if (!is.null(ov)) {
  rows[[1L]] <- data.frame(
    subgroup = "Overall", level = "All patients", n = nrow(df), events = ov$events,
    estimate = round(ov$est, 4), ci_low = round(ov$lo, 4), ci_high = round(ov$hi, 4),
    pvalue = signif(ov$p, 4), p_interaction = NA_real_, stringsAsFactors = FALSE
  )
}

p_int_map <- list()
for (sg in opts$subgroups) {
  v <- df[[sg]]
  nv <- suppressWarnings(as.numeric(v))
  if (sum(!is.na(nv)) >= 0.85 * max(1L, sum(!is.na(v))) && length(unique(nv[!is.na(nv)])) > 4L) {
    med <- stats::median(nv, na.rm = TRUE)
    sg_fac <- factor(ifelse(is.na(nv), NA_character_, ifelse(nv >= med, paste0(">=", signif(med, 3)), paste0("<", signif(med, 3)))))
  } else {
    sg_fac <- as.factor(trimws(as.character(v)))
  }
  sub_all <- df[!is.na(sg_fac), , drop = FALSE]
  sub_all$.sg <- droplevels(sg_fac[!is.na(sg_fac)])
  if (nlevels(sub_all$.sg) < 2L) next

  # Formal LRT P for interaction
  adj_part <- if (length(adj_safe) > 0L) paste0(" + ", paste(adj_safe, collapse = " + ")) else ""
  p_int <- tryCatch({
    if (mtype == "cox") {
      f0 <- survival::coxph(stats::as.formula(paste0("survival::Surv(.time, .event) ~ .exp + .sg", adj_part)), data = sub_all)
      f1 <- survival::coxph(stats::as.formula(paste0("survival::Surv(.time, .event) ~ .exp * .sg", adj_part)), data = sub_all)
      as.numeric(anova(f0, f1, test = "Chisq")[2L, "Pr(>|Chi|)"])
    } else if (mtype == "logistic") {
      f0 <- stats::glm(stats::as.formula(paste0(".y ~ .exp + .sg", adj_part)), data = sub_all, family = stats::binomial())
      f1 <- stats::glm(stats::as.formula(paste0(".y ~ .exp * .sg", adj_part)), data = sub_all, family = stats::binomial())
      as.numeric(anova(f0, f1, test = "Chisq")[2L, "Pr(>Chi)"])
    } else {
      f0 <- stats::lm(stats::as.formula(paste0(".y ~ .exp + .sg", adj_part)), data = sub_all)
      f1 <- stats::lm(stats::as.formula(paste0(".y ~ .exp * .sg", adj_part)), data = sub_all)
      as.numeric(anova(f0, f1)[2L, "Pr(>F)"])
    }
  }, error = function(e) NA_real_)
  p_int_map[[sg]] <- p_int

  for (lv in levels(sub_all$.sg)) {
    sd_lv <- sub_all[sub_all$.sg == lv, , drop = FALSE]
    if (nrow(sd_lv) < 8L) next
    res_lv <- fit_stratum(sd_lv)
    if (is.null(res_lv)) next
    rows[[length(rows) + 1L]] <- data.frame(
      subgroup = sg, level = lv, n = nrow(sd_lv), events = res_lv$events,
      estimate = round(res_lv$est, 4), ci_low = round(res_lv$lo, 4), ci_high = round(res_lv$hi, 4),
      pvalue = signif(res_lv$p, 4), p_interaction = signif(p_int, 4), stringsAsFactors = FALSE
    )
  }
}

out_df <- do.call(rbind, rows)
# BH-FDR across unique subgroup interaction p-values
u_p <- unlist(p_int_map)
if (length(u_p) > 0L) {
  fdr_map <- setNames(signif(stats::p.adjust(u_p, method = "BH"), 4), names(u_p))
  out_df$fdr_interaction <- ifelse(out_df$subgroup %in% names(fdr_map), unname(fdr_map[out_df$subgroup]), NA_real_)
} else {
  out_df$fdr_interaction <- NA_real_
}

out_tsv <- file.path(opts$output_dir, "subgroup_interaction.tsv")
write_tsv(out_df, out_tsv)

# Forest plot
plot_df <- out_df
plot_df$row_label <- ifelse(plot_df$subgroup == "Overall", "Overall", paste0(plot_df$subgroup, ": ", plot_df$level, " (n=", plot_df$n, ")"))
plot_df$txt_label <- sprintf("%s %.2f (%.2f-%.2f)%s", metric_name, plot_df$estimate, plot_df$ci_low, plot_df$ci_high,
                             ifelse(is.finite(plot_df$p_interaction), paste0(" | Pint=", plot_df$p_interaction), ""))
plot_df$row_label <- factor(plot_df$row_label, levels = rev(unique(plot_df$row_label)))
plot_df$is_overall <- plot_df$subgroup == "Overall"

p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = estimate, y = row_label, color = is_overall)) +
  ggplot2::geom_vline(xintercept = null_val, linetype = "dashed", color = "#475569", linewidth = 0.8) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0.22, linewidth = 0.9) +
  ggplot2::geom_point(size = 3.0) +
  ggplot2::geom_text(ggplot2::aes(x = max(ci_high, na.rm = TRUE) * (if (null_val == 1) 1.12 else 1.05), label = txt_label),
                     hjust = 0, size = 3.0, color = "#0f172a", show.legend = FALSE) +
  ggplot2::scale_color_manual(values = c("TRUE" = "#cc503e", "FALSE" = "#1d6996"), guide = "none") +
  ggplot2::labs(
    title = paste0("Subgroup & Interaction Forest Plot (", toupper(mtype), "): ", opts$exposure_col),
    x = paste0(metric_name, " (95% CI)"), y = NULL
  ) +
  theme_phi(base_size = 10)
if (null_val == 1.0) p <- p + ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.08, 0.65))) else p <- p + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.65)))

fig_path <- file.path(opts$output_dir, "subgroup_forest_plot.png")
save_ggplot(p, fig_path, width = 10.2, height = max(4.4, 0.44 * nrow(plot_df) + 2.0))

art <- write_artifact(out_tsv, "clin_subgroup_interaction", "Subgroup Interaction Results", inputs = opts$clinical)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  model_type = mtype,
  metric = metric_name,
  n_rows = nrow(out_df),
  subgroup_tsv = normalizePath(out_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
