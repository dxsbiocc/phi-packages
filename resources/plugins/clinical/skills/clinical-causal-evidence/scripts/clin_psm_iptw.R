#!/usr/bin/env Rscript
# clin_psm_iptw.R — Propensity Score Matching (MatchIt::matchit 1:k caliper) &
# Stabilized Truncated IPTW (WeightIt::weightit) with covariate balance SMD audit
# (cobalt::bal.tab), Love plot, and matched/weighted causal outcome estimation.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("MatchIt")
require_pkg("WeightIt")
require_pkg("cobalt")
require_pkg("survival")
require_pkg("sandwich")
require_pkg("lmtest")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--treatment_col", dest = "treatment_col", type = "character", required = TRUE),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--treated_label", dest = "treated_label", type = "character", default = NULL),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", default = NULL),
  list(flag = "--outcome_type", dest = "outcome_type", type = "character", default = "auto"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = NULL),
  list(flag = "--method", dest = "method", type = "character", default = "both"),
  list(flag = "--caliper_sd", dest = "caliper_sd", type = "double", default = 0.2),
  list(flag = "--ratio", dest = "ratio", type = "integer", default = 1L),
  list(flag = "--truncate_pct", dest = "truncate_pct", type = "double", default = 0.01),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Propensity Score Matching (MatchIt) and Stabilized IPTW (WeightIt) with SMD balance")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
for (req_c in c(opts$treatment_col, opts$covariates)) {
  if (!(req_c %in% colnames(df))) fail(paste0("Column '", req_c, "' not found."))
}

tr_res <- normalize_binary(df[[opts$treatment_col]], opts$treated_label)
df$.treat <- tr_res$y

cov_safe <- make.names(opts$covariates, unique = TRUE)
for (i in seq_along(opts$covariates)) {
  orig <- opts$covariates[[i]]
  sn <- cov_safe[[i]]
  v <- df[[orig]]
  num_v <- suppressWarnings(as.numeric(v))
  if (sum(!is.na(num_v)) >= 0.85 * max(1L, sum(!is.na(v))) && length(unique(num_v[!is.na(num_v)])) > 3L) {
    df[[sn]] <- num_v
  } else {
    df[[sn]] <- as.factor(trimws(as.character(v)))
  }
}

keep_cols <- c(".treat", cov_safe)
df <- df[!is.na(df$.treat) & stats::complete.cases(df[, keep_cols, drop = FALSE]), , drop = FALSE]
if (sum(df$.treat == 1L) < 10L || sum(df$.treat == 0L) < 10L) {
  fail("Need >= 10 treated and >= 10 control subjects with complete covariates for PSM/IPTW.")
}

ps_fml <- stats::as.formula(paste0(".treat ~ ", paste(cov_safe, collapse = " + ")))
warnings_out <- character(0)
bal_rows <- list()

# Baseline unadjusted balance
bt_unadj <- cobalt::bal.tab(ps_fml, data = df, s.d.denom = "pooled", binary = "std")$Balance
bal_rows[["Unadjusted"]] <- data.frame(
  covariate = rownames(bt_unadj),
  method = "Unadjusted",
  smd = round(abs(as.numeric(bt_unadj$Diff.Un)), 4),
  stringsAsFactors = FALSE
)

matched_df <- NULL
matched_tsv <- NULL
psm_effect <- NULL
iptw_effect <- NULL

fit_outcome_effect <- function(dat, weights_vec = NULL, label = "") {
  if (is.null(opts$outcome_col) || !nzchar(opts$outcome_col)) return(NULL)
  if (!(opts$outcome_col %in% colnames(dat))) fail(paste0("outcome_col '", opts$outcome_col, "' not found."))
  otype <- tolower(trimws(opts$outcome_type))
  if (otype == "auto") {
    if (!is.null(opts$time_col) && nzchar(opts$time_col)) otype <- "survival"
    else if (length(unique(dat[[opts$outcome_col]][!is.na(dat[[opts$outcome_col]])])) == 2L) otype <- "binary"
    else otype <- "continuous"
  }
  w <- if (is.null(weights_vec)) rep(1, nrow(dat)) else weights_vec
  if (otype == "survival") {
    t_v <- suppressWarnings(as.numeric(dat[[opts$time_col]]))
    e_v <- normalize_event(dat[[opts$outcome_col]])
    ok <- is.finite(t_v) & t_v > 0 & !is.na(e_v)
    sub <- dat[ok, , drop = FALSE]; sub$.t <- t_v[ok]; sub$.e <- e_v[ok]; sub$.w <- w[ok]
    fit <- survival::coxph(survival::Surv(.t, .e) ~ .treat, data = sub, weights = .w, robust = TRUE)
    sm <- summary(fit)
    list(method = label, outcome_type = "survival", metric = "HR",
         estimate = round(sm$conf.int[1L, "exp(coef)"], 4),
         ci_low = round(sm$conf.int[1L, "lower .95"], 4),
         ci_high = round(sm$conf.int[1L, "upper .95"], 4),
         pvalue = signif(sm$coefficients[1L, "Pr(>|z|)"], 4), n = nrow(sub))
  } else if (otype == "binary") {
    y_v <- normalize_binary(dat[[opts$outcome_col]])$y
    ok <- !is.na(y_v)
    sub <- dat[ok, , drop = FALSE]; sub$.y <- y_v[ok]; sub$.w <- w[ok]
    fit <- suppressWarnings(stats::glm(.y ~ .treat, data = sub, weights = .w, family = stats::binomial()))
    ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))
    b <- ct[".treat", "Estimate"]; se <- ct[".treat", "Std. Error"]
    list(method = label, outcome_type = "binary", metric = "OR",
         estimate = round(exp(b), 4), ci_low = round(exp(b - 1.96 * se), 4), ci_high = round(exp(b + 1.96 * se), 4),
         pvalue = signif(ct[".treat", "Pr(>|z|)"], 4), n = nrow(sub))
  } else {
    y_v <- suppressWarnings(as.numeric(dat[[opts$outcome_col]]))
    ok <- is.finite(y_v)
    sub <- dat[ok, , drop = FALSE]; sub$.y <- y_v[ok]; sub$.w <- w[ok]
    fit <- stats::lm(.y ~ .treat, data = sub, weights = .w)
    ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))
    b <- ct[".treat", "Estimate"]; se <- ct[".treat", "Std. Error"]
    list(method = label, outcome_type = "continuous", metric = "MeanDiff",
         estimate = round(b, 4), ci_low = round(b - 1.96 * se, 4), ci_high = round(b + 1.96 * se, 4),
         pvalue = signif(ct[".treat", "Pr(>|t|)"], 4), n = nrow(sub))
  }
}

# 1. PSM via MatchIt::matchit
if (opts$method %in% c("both", "psm")) {
  m_out <- MatchIt::matchit(
    ps_fml, data = df, method = "nearest", distance = "glm",
    caliper = opts$caliper_sd, ratio = max(1L, min(5L, as.integer(opts$ratio)))
  )
  matched_df <- MatchIt::match.data(m_out)
  bt_psm <- cobalt::bal.tab(m_out, s.d.denom = "pooled", binary = "std")$Balance
  bal_rows[["PSM"]] <- data.frame(
    covariate = rownames(bt_psm),
    method = "PSM",
    smd = round(abs(as.numeric(bt_psm$Diff.Adj)), 4),
    stringsAsFactors = FALSE
  )
  matched_tsv <- file.path(opts$output_dir, "psm_matched_cohort.tsv")
  write_tsv(matched_df, matched_tsv)
  psm_effect <- fit_outcome_effect(matched_df, weights_vec = matched_df$weights, label = "PSM")
}

# 2. Stabilized IPTW via WeightIt::weightit + trimming
if (opts$method %in% c("both", "iptw")) {
  w_out <- WeightIt::weightit(ps_fml, data = df, method = "glm", estimand = "ATE", stabilize = TRUE)
  if (opts$truncate_pct > 0 && opts$truncate_pct < 0.25) {
    w_out <- WeightIt::trim(w_out, at = opts$truncate_pct, lower = TRUE)
  }
  bt_iptw <- cobalt::bal.tab(w_out, s.d.denom = "pooled", binary = "std")$Balance
  bal_rows[["IPTW"]] <- data.frame(
    covariate = rownames(bt_iptw),
    method = "IPTW",
    smd = round(abs(as.numeric(bt_iptw$Diff.Adj)), 4),
    stringsAsFactors = FALSE
  )
  iptw_effect <- fit_outcome_effect(df, weights_vec = w_out$weights, label = "IPTW")
}

bal_df <- do.call(rbind, bal_rows)
bal_df <- bal_df[is.finite(bal_df$smd) & bal_df$covariate != "distance", , drop = FALSE]
bal_tsv <- file.path(opts$output_dir, "covariate_balance_smd.tsv")
write_tsv(bal_df, bal_tsv)

max_post_smd <- max(bal_df$smd[bal_df$method != "Unadjusted"], na.rm = TRUE)
if (is.finite(max_post_smd) && max_post_smd >= 0.10) {
  warnings_out <- c(warnings_out, paste0("Residual covariate imbalance detected (max |SMD| = ", max_post_smd, " >= 0.10); consider doubly robust adjustment."))
}

# Love plot
bal_df$covariate <- factor(bal_df$covariate, levels = rev(unique(bal_df$covariate)))
p <- ggplot2::ggplot(bal_df, ggplot2::aes(x = smd, y = covariate, color = method, shape = method)) +
  ggplot2::geom_vline(xintercept = 0.10, linetype = "dashed", color = "#cc503e", linewidth = 0.8) +
  ggplot2::geom_point(size = 3.2) +
  ggplot2::scale_color_manual(values = c("Unadjusted" = "#64748b", "PSM" = "#1d6996", "IPTW" = "#0f8554")) +
  ggplot2::labs(
    title = "Propensity Score Covariate Balance (Love Plot)",
    subtitle = "Dashed line: |SMD| = 0.10 balance threshold",
    x = "Absolute Standardized Mean Difference (|SMD|)", y = NULL, color = "Method", shape = "Method"
  ) +
  theme_phi(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "psm_iptw_diagnostics.png")
save_ggplot(p, fig_path, width = 8.0, height = max(4.4, 0.42 * length(unique(bal_df$covariate)) + 2.0))

arts <- list(write_artifact(bal_tsv, "clin_psm_iptw", "Covariate Balance SMD Table", inputs = opts$clinical))
if (!is.null(matched_tsv)) arts <- c(arts, list(write_artifact(matched_tsv, "clin_psm_iptw", "PSM Matched Cohort", inputs = opts$clinical)))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  treatment_col = opts$treatment_col,
  treated_label = tr_res$positive,
  n_total = nrow(df),
  n_treated = sum(df$.treat == 1L),
  n_control = sum(df$.treat == 0L),
  n_matched = if (!is.null(matched_df)) nrow(matched_df) else NULL,
  max_post_adjustment_smd = if (is.finite(max_post_smd)) round(max_post_smd, 4) else NULL,
  psm_outcome_effect = psm_effect,
  iptw_outcome_effect = iptw_effect,
  balance_tsv = normalizePath(bal_tsv, mustWork = FALSE),
  matched_cohort_tsv = if (!is.null(matched_tsv)) normalizePath(matched_tsv, mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = arts,
  warnings = as.list(warnings_out)
))
