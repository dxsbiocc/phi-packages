#!/usr/bin/env Rscript
# clin_meta.R — Study-level Meta-Analysis powered by metafor:
# Fixed-Effect (FE), Random-Effects (REML, DerSimonian-Laird, Hartung-Knapp-Sidik-Jonkman),
# Q, I^2, tau^2, 95% prediction interval, Egger's publication bias test (metafor::regtest),
# subgroup Q_M moderation, Leave-One-Out sensitivity (metafor::leave1out), and forest/funnel plots.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("metafor")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--studies", dest = "studies", type = "character", required = TRUE),
  list(flag = "--study_col", dest = "study_col", type = "character", required = TRUE),
  list(flag = "--effect_col", dest = "effect_col", type = "character", default = NULL),
  list(flag = "--se_col", dest = "se_col", type = "character", default = NULL),
  list(flag = "--ci_low_col", dest = "ci_low_col", type = "character", default = NULL),
  list(flag = "--ci_high_col", dest = "ci_high_col", type = "character", default = NULL),
  list(flag = "--is_ratio_scale", dest = "is_ratio_scale", type = "logical", default = FALSE),
  list(flag = "--ai_col", dest = "ai_col", type = "character", default = NULL),
  list(flag = "--bi_col", dest = "bi_col", type = "character", default = NULL),
  list(flag = "--ci_col", dest = "ci_col", type = "character", default = NULL),
  list(flag = "--di_col", dest = "di_col", type = "character", default = NULL),
  list(flag = "--measure", dest = "measure", type = "character", default = "OR"),
  list(flag = "--subgroup_col", dest = "subgroup_col", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Study-level Fixed/Random-Effects Meta-Analysis via metafor")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$studies)
if (!(opts$study_col %in% colnames(df))) fail(paste0("study_col '", opts$study_col, "' not found."))

has_2x2 <- !is.null(opts$ai_col) && !is.null(opts$bi_col) && !is.null(opts$ci_col) && !is.null(opts$di_col)
exp_transform <- FALSE

if (has_2x2) {
  for (cc in c(opts$ai_col, opts$bi_col, opts$ci_col, opts$di_col)) {
    if (!(cc %in% colnames(df))) fail(paste0("2x2 column '", cc, "' not found."))
  }
  meas <- toupper(trimws(opts$measure))
  if (!(meas %in% c("OR", "RR", "RD"))) fail("--measure must be OR, RR, or RD.")
  es <- metafor::escalc(
    measure = meas,
    ai = suppressWarnings(as.numeric(df[[opts$ai_col]])),
    bi = suppressWarnings(as.numeric(df[[opts$bi_col]])),
    ci = suppressWarnings(as.numeric(df[[opts$ci_col]])),
    di = suppressWarnings(as.numeric(df[[opts$di_col]])),
    add = 0.5, to = "only0", data = df
  )
  df$yi <- as.numeric(es$yi)
  df$vi <- as.numeric(es$vi)
  exp_transform <- meas %in% c("OR", "RR")
} else {
  if (is.null(opts$effect_col) || !(opts$effect_col %in% colnames(df))) {
    fail("Provide either 2x2 count columns (--ai_col..--di_col) or --effect_col with --se_col / --ci_low_col + --ci_high_col.")
  }
  eff <- suppressWarnings(as.numeric(df[[opts$effect_col]]))
  if (opts$is_ratio_scale) {
    if (any(eff <= 0, na.rm = TRUE)) fail("Ratio-scale effects must be strictly > 0.")
    df$yi <- log(eff)
    exp_transform <- TRUE
  } else {
    df$yi <- eff
  }
  if (!is.null(opts$se_col) && opts$se_col %in% colnames(df)) {
    se <- suppressWarnings(as.numeric(df[[opts$se_col]]))
    df$vi <- se^2
  } else if (!is.null(opts$ci_low_col) && !is.null(opts$ci_high_col)) {
    lo <- suppressWarnings(as.numeric(df[[opts$ci_low_col]]))
    hi <- suppressWarnings(as.numeric(df[[opts$ci_high_col]]))
    se <- if (opts$is_ratio_scale) (log(hi) - log(lo)) / (2 * 1.959964) else (hi - lo) / (2 * 1.959964)
    df$vi <- se^2
  } else {
    fail("Provide --se_col or both --ci_low_col and --ci_high_col.")
  }
}

df <- df[is.finite(df$yi) & is.finite(df$vi) & df$vi > 0, , drop = FALSE]
if (nrow(df) < 2L) fail("Need at least 2 valid studies for meta-analysis.")

fit_fe <- metafor::rma(yi = yi, vi = vi, data = df, method = "FE")
fit_dl <- metafor::rma(yi = yi, vi = vi, data = df, method = "DL")
fit_reml <- metafor::rma(yi = yi, vi = vi, data = df, method = "REML", test = "knha")
pred_reml <- metafor::predict.rma(fit_reml)

tf <- function(x) if (exp_transform) exp(x) else x

summarize_rma <- function(fit, label, pr = NULL) {
  data.frame(
    model = label,
    k = fit$k,
    estimate = round(tf(as.numeric(fit$b[[1L]])), 4),
    ci_low = round(tf(as.numeric(fit$ci.lb)), 4),
    ci_high = round(tf(as.numeric(fit$ci.ub)), 4),
    pi_low = if (!is.null(pr) && is.finite(pr$pi.lb)) round(tf(as.numeric(pr$pi.lb)), 4) else NA_real_,
    pi_high = if (!is.null(pr) && is.finite(pr$pi.ub)) round(tf(as.numeric(pr$pi.ub)), 4) else NA_real_,
    pvalue = signif(as.numeric(fit$pval), 4),
    Q = round(as.numeric(fit$QE), 4),
    Q_pvalue = signif(as.numeric(fit$QEp), 4),
    I2_pct = round(as.numeric(fit$I2), 2),
    tau2 = round(as.numeric(fit$tau2), 5),
    stringsAsFactors = FALSE
  )
}

sum_df <- rbind(
  summarize_rma(fit_fe, "Fixed-Effect"),
  summarize_rma(fit_dl, "Random-Effects (DL)"),
  summarize_rma(fit_reml, "Random-Effects (REML + HKSJ)", pr = pred_reml)
)
sum_tsv <- file.path(opts$output_dir, "meta_summary.tsv")
write_tsv(sum_df, sum_tsv)

# Egger's regression test (only meaningful when k >= 3; warn if k < 10)
warnings_out <- character(0)
egger_p <- NA_real_
if (nrow(df) >= 3L) {
  eg <- tryCatch(metafor::regtest(fit_reml, model = "rma"), error = function(e) NULL)
  if (!is.null(eg)) egger_p <- signif(as.numeric(eg$pval), 4)
  if (nrow(df) < 10L) warnings_out <- c(warnings_out, paste0("k=", nrow(df), " studies (< 10): Egger's funnel asymmetry test has low statistical power."))
}

# Leave-One-Out sensitivity
loo <- metafor::leave1out(fit_reml)
loo_df <- data.frame(
  omitted_study = as.character(df[[opts$study_col]]),
  estimate = round(tf(as.numeric(loo$estimate)), 4),
  ci_low = round(tf(as.numeric(loo$ci.lb)), 4),
  ci_high = round(tf(as.numeric(loo$ci.ub)), 4),
  pvalue = signif(as.numeric(loo$pval), 4),
  I2_pct = round(as.numeric(loo$I2), 2),
  stringsAsFactors = FALSE
)
loo_tsv <- file.path(opts$output_dir, "meta_leave_one_out.tsv")
write_tsv(loo_df, loo_tsv)

# Optional subgroup moderation Q_M
subgroup_qm_p <- NULL
if (!is.null(opts$subgroup_col) && opts$subgroup_col %in% colnames(df)) {
  df$.sg <- as.factor(trimws(as.character(df[[opts$subgroup_col]])))
  if (nlevels(df$.sg) >= 2L) {
    fit_sg <- tryCatch(metafor::rma(yi = yi, vi = vi, mods = ~ .sg, data = df, method = "REML"), error = function(e) NULL)
    if (!is.null(fit_sg)) subgroup_qm_p <- signif(as.numeric(fit_sg$QMp), 4)
  }
}

# Publication-grade Forest + Funnel figure using metafor native devices
fig_path <- file.path(opts$output_dir, "meta_forest_funnel.png")
open_png_device(fig_path, width = 12.0, height = max(5.4, 0.42 * nrow(df) + 3.0), res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4, 3, 2))
metafor::forest(
  fit_reml,
  slab = as.character(df[[opts$study_col]]),
  atransf = if (exp_transform) exp else FALSE,
  xlab = if (exp_transform) "Effect Size (Ratio Scale)" else "Effect Size",
  main = paste0("Random-Effects Forest Plot (I2=", round(fit_reml$I2, 1), "%, tau2=", round(fit_reml$tau2, 3), ")")
)
metafor::funnel(fit_reml, main = paste0("Funnel Plot (Egger p=", ifelse(is.finite(egger_p), egger_p, "NA"), ")"))
grDevices::dev.off()

art1 <- write_artifact(sum_tsv, "clin_meta", "Meta-Analysis Pooled Summary", inputs = opts$studies)
art2 <- write_artifact(loo_tsv, "clin_meta", "Leave-One-Out Sensitivity Table", inputs = opts$studies)

emit(list(
  studies = normalizePath(opts$studies, mustWork = FALSE),
  k_studies = nrow(df),
  ratio_scale = exp_transform,
  reml_hksj_estimate = sum_df$estimate[[3L]],
  reml_hksj_95ci = c(sum_df$ci_low[[3L]], sum_df$ci_high[[3L]]),
  prediction_interval_95 = c(sum_df$pi_low[[3L]], sum_df$pi_high[[3L]]),
  I2_pct = sum_df$I2_pct[[3L]],
  Q_pvalue = sum_df$Q_pvalue[[3L]],
  egger_pvalue = if (is.finite(egger_p)) egger_p else NULL,
  subgroup_qm_pvalue = subgroup_qm_p,
  summary_tsv = normalizePath(sum_tsv, mustWork = FALSE),
  leave_one_out_tsv = normalizePath(loo_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2),
  warnings = as.list(warnings_out)
))
