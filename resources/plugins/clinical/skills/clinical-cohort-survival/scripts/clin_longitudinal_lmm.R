#!/usr/bin/env Rscript
# clin_longitudinal_lmm.R — Longitudinal Repeated-Measures Linear Mixed-Effects Model
# (LMM / MMRM) with Subject Random Effects, Treatment-by-Visit Contrasts & ICC.
#
# Methodological References:
#   1. Laird NM, Ware JH. "Random-Effects Models for Longitudinal Data."
#      Biometrics 38(4):963-974 (1982). doi:10.2307/2529876.
#      -> REML linear mixed-effects modeling for repeated clinical measurements.
#   2. Mallinckrodt CH, Lane PW, Schnell D, Peng Y, Mancuso JP. "Recommendations
#      for the Primary Analysis of Continuous Endpoints in Longitudinal Clinical
#      Trials." Drug Information Journal 42(4):303-319 (2008).
#      doi:10.1177/009286150804200402.
#      -> MMRM treatment-by-visit interaction, baseline adjustment, and visit-specific
#         marginal treatment contrasts with 95% confidence intervals.
#   3. Pinheiro JC, Bates DM. "Mixed-Effects Models in S and S-PLUS."
#      Springer (2000). doi:10.1007/b98882. (nlme::lme REML & ML nested LRT).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("nlme")
require_pkg("ggplot2")
suppressPackageStartupMessages({
  library(nlme)
  library(ggplot2)
})

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Long-format longitudinal clinical dataset TSV/CSV"),
  list(flag = "--subject_col", dest = "subject_col", type = "character", default = "subject_id",
       help = "Subject/patient identifier column (default subject_id)"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = "visit",
       help = "Visit or follow-up time column (default visit)"),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE,
       help = "Continuous longitudinal outcome column"),
  list(flag = "--group_col", dest = "group_col", type = "character", required = TRUE,
       help = "Treatment or exposure arm column"),
  list(flag = "--case", dest = "case", type = "character", default = NULL,
       help = "Active/treatment arm level (defaults to 2nd sorted level)"),
  list(flag = "--control", dest = "control", type = "character", default = NULL,
       help = "Control/placebo arm level (defaults to 1st sorted level)"),
  list(flag = "--time_mode", dest = "time_mode", type = "character", default = "factor",
       help = "Model time as discrete visits ('factor' = MMRM) or linear trend ('continuous')"),
  list(flag = "--random_slope", dest = "random_slope", type = "logical", default = FALSE,
       help = "Include random subject slope in continuous time mode (falls back to random intercept if non-convergent)"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Optional comma-separated baseline confounding covariates"),
  list(flag = "--conf_level", dest = "conf_level", type = "double", default = 0.95,
       help = "Confidence interval level (default 0.95)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for fixed effects, visit contrasts, model summary, and overview PNG")
), description = "Longitudinal repeated-measures LMM / MMRM with Treatment x Visit contrasts and ICC")

t_mode <- tolower(trimws(opts$time_mode))
if (!(t_mode %in% c("factor", "continuous"))) fail("--time_mode must be 'factor' or 'continuous'.")
if (!is.finite(opts$conf_level) || opts$conf_level <= 0.5 || opts$conf_level >= 1.0) {
  fail("--conf_level must be in (0.5, 1).")
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df_raw <- read_clinical_table(opts$input)

for (req_c in c(opts$subject_col, opts$time_col, opts$outcome_col, opts$group_col)) {
  if (!(req_c %in% colnames(df_raw))) fail(paste0("Required column not found in input: ", req_c))
}

warnings_list <- character(0)

# Clean core columns
subj <- trimws(as.character(df_raw[[opts$subject_col]]))
grp <- trimws(as.character(df_raw[[opts$group_col]]))
out_y <- suppressWarnings(as.numeric(as.character(df_raw[[opts$outcome_col]])))
time_raw <- trimws(as.character(df_raw[[opts$time_col]]))
time_num <- suppressWarnings(as.numeric(time_raw))

valid_core <- !is.na(subj) & nzchar(subj) &
  !is.na(grp) & nzchar(grp) & !(tolower(grp) %in% c("na", "nan", "null")) &
  is.finite(out_y) &
  !is.na(time_raw) & nzchar(time_raw) & !(tolower(time_raw) %in% c("na", "nan", "null"))

if (t_mode == "continuous") {
  valid_core <- valid_core & is.finite(time_num)
}

df <- df_raw[valid_core, , drop = FALSE]
subj <- subj[valid_core]; grp <- grp[valid_core]; out_y <- out_y[valid_core]
time_raw <- time_raw[valid_core]; time_num <- time_num[valid_core]

levels_avail <- sort(unique(grp))
if (length(levels_avail) < 2L) fail("group_col must contain at least 2 distinct levels.")
ctrl_lvl <- if (!is.null(opts$control) && nzchar(opts$control)) trimws(opts$control) else levels_avail[[1L]]
case_lvl <- if (!is.null(opts$case) && nzchar(opts$case)) trimws(opts$case) else {
  rem <- setdiff(levels_avail, ctrl_lvl)
  if (length(rem) == 0L) fail("Could not resolve distinct --case level.")
  rem[[1L]]
}
if (identical(ctrl_lvl, case_lvl)) fail("--case and --control must be distinct.")
if (!(ctrl_lvl %in% levels_avail)) fail(paste0("--control not found: ", ctrl_lvl))
if (!(case_lvl %in% levels_avail)) fail(paste0("--case not found: ", case_lvl))

keep_two <- grp %in% c(ctrl_lvl, case_lvl)
df <- df[keep_two, , drop = FALSE]
subj <- subj[keep_two]; grp <- grp[keep_two]; out_y <- out_y[keep_two]
time_raw <- time_raw[keep_two]; time_num <- time_num[keep_two]

# Build modeling data frame
mod_df <- data.frame(
  .subject = factor(subj),
  .group = factor(grp, levels = c(ctrl_lvl, case_lvl)),
  .outcome = out_y,
  stringsAsFactors = FALSE
)

# Natural visit ordering: numeric values first, then embedded numbers (e.g. V0, V2, V10 / Week 0, Week 12), Baseline first
order_visit_levels <- function(raw_vals, num_vals) {
  if (all(is.finite(num_vals))) {
    return(as.character(sort(unique(num_vals))))
  }
  u_vals <- unique(raw_vals)
  is_base <- tolower(u_vals) %in% c("baseline", "base", "screening", "screen", "pre", "t0", "v0", "day0", "day 0", "week0", "week 0")
  emb <- suppressWarnings(as.numeric(sub("^[^0-9.-]*(-?[0-9]+(?:\\.[0-9]+)?).*$", "\\1", u_vals)))
  has_emb <- grepl("[0-9]", u_vals) & is.finite(emb)
  if (all(has_emb | is_base)) {
    sort_key <- ifelse(is_base & !has_emb, -Inf, emb)
    return(u_vals[order(sort_key, u_vals)])
  }
  u_vals
}

if (t_mode == "factor") {
  visit_lvls <- order_visit_levels(time_raw, time_num)
  if (all(is.finite(time_num))) {
    mod_df$.time <- factor(as.character(time_num), levels = visit_lvls)
  } else {
    mod_df$.time <- factor(time_raw, levels = visit_lvls)
  }
  if (nlevels(mod_df$.time) < 2L) fail("Need at least 2 distinct visits in --time_col.")
} else {
  mod_df$.time <- time_num
  if (length(unique(time_num)) < 2L) fail("Need at least 2 distinct numeric time points.")
}

# Add optional covariates
covs_req <- setdiff(split_csv_arg(opts$covariates), c(opts$subject_col, opts$time_col, opts$outcome_col, opts$group_col))
missing_covs <- setdiff(covs_req, colnames(df))
if (length(missing_covs) > 0L) {
  warnings_list <- c(warnings_list, paste0("Covariate(s) not found in input: ", paste(missing_covs, collapse = ", ")))
}
covs <- covs_req[covs_req %in% colnames(df)]
kept_covs <- character(0)
for (cv in covs) {
  vc <- trimws(as.character(df[[cv]]))
  vc[!nzchar(vc) | tolower(vc) %in% c("na", "nan", "null", "none")] <- NA_character_
  if (all(is.na(vc))) next
  nv <- suppressWarnings(as.numeric(vc))
  non_na_frac <- mean(!is.na(nv[!is.na(vc)]))
  if (is.finite(non_na_frac) && non_na_frac >= 0.9 && length(unique(nv[!is.na(nv)])) > 1L) {
    mod_df[[cv]] <- nv
    kept_covs <- c(kept_covs, cv)
  } else {
    fv <- factor(vc)
    if (nlevels(fv) >= 2L) {
      mod_df[[cv]] <- fv
      kept_covs <- c(kept_covs, cv)
    }
  }
}

cc <- stats::complete.cases(mod_df)
if (sum(cc) < 8L) fail("Fewer than 8 complete observations remain after filtering missing values.")
mod_df <- droplevels(mod_df[cc, , drop = FALSE])

# In factor mode, ensure every visit has observations in both arms so .group * .time is identifiable
if (t_mode == "factor") {
  vt <- table(mod_df$.time, mod_df$.group)
  valid_visits <- rownames(vt)[rowSums(vt > 0) == 2L]
  dropped_visits <- setdiff(levels(mod_df$.time), valid_visits)
  if (length(dropped_visits) > 0L) {
    warnings_list <- c(warnings_list,
      paste0("Dropped visit(s) missing one treatment arm for identifiable interaction: ", paste(dropped_visits, collapse = ", ")))
    mod_df <- droplevels(mod_df[mod_df$.time %in% valid_visits, , drop = FALSE])
  }
  if (nlevels(mod_df$.time) < 2L) fail("Need at least 2 visits observed in both treatment arms.")
}

n_subjects <- nlevels(mod_df$.subject)
n_obs <- nrow(mod_df)
if (n_subjects < 4L) fail("Need at least 4 distinct subjects for mixed-effects modeling.")
if (n_obs <= n_subjects) fail("Repeated measurements required (observations must exceed number of subjects).")

# Guard against collinear/rank-deficient covariates before nlme::lme
bt_quote <- function(nm) paste0("`", gsub("`", "", nm, fixed = TRUE), "`")
base_X <- stats::model.matrix(.outcome ~ .group * .time, data = mod_df)
if (qr(base_X)$rank < ncol(base_X)) {
  fail("Base .group * .time design matrix is rank-deficient.")
}
final_covs <- character(0)
for (cv in kept_covs) {
  cand_covs <- c(final_covs, cv)
  cand_terms <- paste("+", paste(vapply(cand_covs, bt_quote, character(1L)), collapse = " + "))
  cand_X <- stats::model.matrix(stats::as.formula(paste(".outcome ~ .group * .time", cand_terms)), data = mod_df)
  if (qr(cand_X)$rank < ncol(cand_X) || ncol(cand_X) >= n_obs - 2L) {
    warnings_list <- c(warnings_list, paste0("Dropped collinear/rank-deficient covariate '", cv, "'."))
  } else {
    final_covs <- cand_covs
  }
}
kept_covs <- final_covs

cov_terms <- if (length(kept_covs) > 0L) paste("+", paste(vapply(kept_covs, bt_quote, character(1L)), collapse = " + ")) else ""
form_full <- stats::as.formula(paste(".outcome ~ .group * .time", cov_terms))
form_null <- stats::as.formula(paste(".outcome ~ .group + .time", cov_terms))

ctrl_lme <- nlme::lmeControl(opt = "optim", maxIter = 200L, msMaxIter = 200L)
used_random_slope <- FALSE
fit_reml <- NULL

if (isTRUE(opts$random_slope) && t_mode != "continuous") {
  warnings_list <- c(warnings_list, "--random_slope is only applied in --time_mode continuous; using random intercept for factor MMRM.")
}
if (isTRUE(opts$random_slope) && t_mode == "continuous") {
  fit_reml <- tryCatch(
    nlme::lme(form_full, random = ~ 1 + .time | .subject, data = mod_df, method = "REML", control = ctrl_lme),
    error = function(e) NULL
  )
  if (!is.null(fit_reml)) {
    used_random_slope <- TRUE
  } else {
    warnings_list <- c(warnings_list, "Random-slope model failed to converge; fell back to random-intercept model.")
  }
}

if (is.null(fit_reml)) {
  fit_reml <- tryCatch(
    nlme::lme(form_full, random = ~ 1 | .subject, data = mod_df, method = "REML", control = ctrl_lme),
    error = function(e) fail(paste0("REML LMM fitting failed: ", conditionMessage(e)))
  )
}

# Global Treatment x Time Interaction LRT via ML nested models
rand_form <- if (used_random_slope) ~ 1 + .time | .subject else ~ 1 | .subject
lrt_stat <- NA_real_; lrt_df <- NA_integer_; lrt_pval <- NA_real_
fit_ml_full <- tryCatch(nlme::lme(form_full, random = rand_form, data = mod_df, method = "ML", control = ctrl_lme), error = function(e) NULL)
fit_ml_null <- tryCatch(nlme::lme(form_null, random = rand_form, data = mod_df, method = "ML", control = ctrl_lme), error = function(e) NULL)
if (!is.null(fit_ml_full) && !is.null(fit_ml_null)) {
  lrt_stat <- max(0.0, 2.0 * (as.numeric(stats::logLik(fit_ml_full)) - as.numeric(stats::logLik(fit_ml_null))))
  lrt_df <- as.integer(attr(stats::logLik(fit_ml_full), "df") - attr(stats::logLik(fit_ml_null), "df"))
  if (is.finite(lrt_df) && lrt_df >= 1L) {
    lrt_pval <- stats::pchisq(lrt_stat, df = lrt_df, lower.tail = FALSE)
  }
}

# Fixed-effects table
tt_fix <- summary(fit_reml)$tTable
alpha_ci <- 1.0 - opts$conf_level
t_crit_fix <- stats::qt(1.0 - alpha_ci / 2.0, df = pmax(tt_fix[, "DF"], 1))
fix_df <- data.frame(
  term = rownames(tt_fix),
  estimate = round(tt_fix[, "Value"], 4),
  se = round(tt_fix[, "Std.Error"], 4),
  df = as.integer(tt_fix[, "DF"]),
  t_stat = round(tt_fix[, "t-value"], 4),
  ci_lower = round(tt_fix[, "Value"] - t_crit_fix * tt_fix[, "Std.Error"], 4),
  ci_upper = round(tt_fix[, "Value"] + t_crit_fix * tt_fix[, "Std.Error"], 4),
  pvalue = tt_fix[, "p-value"],
  stringsAsFactors = FALSE
)
rownames(fix_df) <- NULL

# Variance components & ICC
vc_mat <- nlme::VarCorr(fit_reml)
var_int <- suppressWarnings(as.numeric(vc_mat["(Intercept)", "Variance"]))
var_res <- suppressWarnings(as.numeric(vc_mat["Residual", "Variance"]))
icc <- if (is.finite(var_int) && is.finite(var_res) && (var_int + var_res) > 0) {
  var_int / (var_int + var_res)
} else {
  NA_real_
}

# Marginal treatment contrasts (Case - Control) at each visit / evaluation timepoint
beta_hat <- nlme::fixef(fit_reml)
V_beta <- stats::vcov(fit_reml)
df_contrast <- max(min(tt_fix[, "DF"]), 1)

# Build reference covariate row (mean for numeric, reference level for factors)
ref_row <- mod_df[1L, , drop = FALSE]
for (cv in kept_covs) {
  if (is.numeric(mod_df[[cv]])) {
    ref_row[[cv]] <- mean(mod_df[[cv]], na.rm = TRUE)
  } else {
    ref_row[[cv]] <- factor(levels(mod_df[[cv]])[[1L]], levels = levels(mod_df[[cv]]))
  }
}

eval_times <- if (t_mode == "factor") levels(mod_df$.time) else sort(unique(mod_df$.time))
if (t_mode == "continuous" && length(eval_times) > 12L) {
  eval_times <- unique(round(stats::quantile(mod_df$.time, probs = seq(0, 1, length.out = 6L), names = FALSE), 3))
}

contrast_rows <- vector("list", length(eval_times))
traj_rows <- list()
rhs_terms <- stats::delete.response(stats::terms(form_full))
t_crit_c <- stats::qt(1.0 - alpha_ci / 2.0, df = df_contrast)

for (idx_t in seq_along(eval_times)) {
  tv <- eval_times[[idx_t]]
  r_ctrl <- ref_row; r_case <- ref_row
  r_ctrl$.group <- factor(ctrl_lvl, levels = c(ctrl_lvl, case_lvl))
  r_case$.group <- factor(case_lvl, levels = c(ctrl_lvl, case_lvl))
  if (t_mode == "factor") {
    r_ctrl$.time <- factor(tv, levels = levels(mod_df$.time))
    r_case$.time <- factor(tv, levels = levels(mod_df$.time))
  } else {
    r_ctrl$.time <- as.numeric(tv)
    r_case$.time <- as.numeric(tv)
  }
  X_ctrl <- stats::model.matrix(rhs_terms, data = r_ctrl)[1L, ]
  X_case <- stats::model.matrix(rhs_terms, data = r_case)[1L, ]
  c_diff <- X_case - X_ctrl

  mu_ctrl <- sum(X_ctrl * beta_hat)
  se_ctrl <- sqrt(max(as.numeric(t(X_ctrl) %*% V_beta %*% X_ctrl), 0.0))
  mu_case <- sum(X_case * beta_hat)
  se_case <- sqrt(max(as.numeric(t(X_case) %*% V_beta %*% X_case), 0.0))

  diff_est <- sum(c_diff * beta_hat)
  diff_se <- sqrt(max(as.numeric(t(c_diff) %*% V_beta %*% c_diff), 0.0))
  t_val <- if (diff_se > 1e-12) diff_est / diff_se else 0.0
  p_val <- 2.0 * stats::pt(abs(t_val), df = df_contrast, lower.tail = FALSE)

  contrast_rows[[idx_t]] <- data.frame(
    visit = as.character(tv),
    mean_control = round(mu_ctrl, 4),
    mean_case = round(mu_case, 4),
    diff_case_minus_control = round(diff_est, 4),
    se = round(diff_se, 4),
    ci_lower = round(diff_est - t_crit_c * diff_se, 4),
    ci_upper = round(diff_est + t_crit_c * diff_se, 4),
    t_stat = round(t_val, 4),
    pvalue = p_val,
    stringsAsFactors = FALSE
  )

  traj_rows[[length(traj_rows) + 1L]] <- data.frame(
    visit = as.character(tv), visit_order = idx_t, condition = ctrl_lvl,
    mean = mu_ctrl, ci_lo = mu_ctrl - t_crit_c * se_ctrl, ci_hi = mu_ctrl + t_crit_c * se_ctrl,
    stringsAsFactors = FALSE
  )
  traj_rows[[length(traj_rows) + 1L]] <- data.frame(
    visit = as.character(tv), visit_order = idx_t, condition = case_lvl,
    mean = mu_case, ci_lo = mu_case - t_crit_c * se_case, ci_hi = mu_case + t_crit_c * se_case,
    stringsAsFactors = FALSE
  )
}

contrast_df <- do.call(rbind, contrast_rows)
contrast_df$fdr <- stats::p.adjust(contrast_df$pvalue, method = "BH")
traj_df <- do.call(rbind, traj_rows)

mod_summary_df <- data.frame(
  metric = c("n_subjects", "n_observations", "time_mode", "random_slope", "var_subject_intercept",
             "var_residual", "icc", "interaction_lrt_stat", "interaction_lrt_df", "interaction_lrt_pvalue",
             "aic_reml", "bic_reml"),
  value = c(as.character(n_subjects), as.character(n_obs), t_mode, as.character(used_random_slope),
            as.character(round(var_int, 5)), as.character(round(var_res, 5)), as.character(round(icc, 4)),
            as.character(round(lrt_stat, 4)), as.character(lrt_df), as.character(signif(lrt_pval, 4)),
            as.character(round(stats::AIC(fit_reml), 2)), as.character(round(stats::BIC(fit_reml), 2))),
  stringsAsFactors = FALSE
)

fix_tsv <- file.path(opts$output_dir, "lmm_fixed_effects.tsv")
con_tsv <- file.path(opts$output_dir, "lmm_visit_contrasts.tsv")
sum_tsv <- file.path(opts$output_dir, "lmm_model_summary.tsv")
write_tsv(fix_df, fix_tsv)
write_tsv(contrast_df, con_tsv)
write_tsv(mod_summary_df, sum_tsv)

# --- 2-panel publication-grade figure ---
cond_cols <- stats::setNames(c("#1d6996", "#cc503e"), c(ctrl_lvl, case_lvl))
traj_df$visit <- factor(traj_df$visit, levels = as.character(eval_times))
traj_df$condition <- factor(traj_df$condition, levels = c(ctrl_lvl, case_lvl))

p_traj <- ggplot(traj_df, aes(x = visit, y = mean, color = condition, group = condition)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi, fill = condition), alpha = 0.16, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.4) +
  scale_color_manual(values = cond_cols) +
  scale_fill_manual(values = cond_cols) +
  labs(
    title = paste0("A. Longitudinal Marginal Trajectory: ", opts$outcome_col),
    subtitle = sprintf("n=%d subjects (%d obs) | ICC=%.2f | Group x Time LRT p=%s",
                       n_subjects, n_obs, ifelse(is.finite(icc), icc, 0),
                       ifelse(is.finite(lrt_pval), sprintf("%.2g", lrt_pval), "NA")),
    x = opts$time_col,
    y = paste0("Estimated Marginal Mean (", opts$outcome_col, ")"),
    color = opts$group_col, fill = opts$group_col
  ) +
  theme_phi(base_size = 9.5)

con_plot <- contrast_df
con_plot$visit <- factor(con_plot$visit, levels = rev(as.character(eval_times)))
con_plot$sig <- ifelse(is.finite(con_plot$fdr) & con_plot$fdr < 0.05, "FDR < 0.05", "NS")

p_forest <- ggplot(con_plot, aes(x = diff_case_minus_control, y = visit, color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), orientation = "y", width = 0.22, linewidth = 0.8) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("FDR < 0.05" = "#cc503e", "NS" = "#64748b")) +
  labs(
    title = paste0("B. Visit-Specific Treatment Effect (", case_lvl, " - ", ctrl_lvl, ")"),
    subtitle = sprintf("%.0f%% Confidence Intervals (REML LMM)", opts$conf_level * 100),
    x = sprintf("Difference in %s (%.0f%% CI)", opts$outcome_col, opts$conf_level * 100),
    y = opts$time_col,
    color = "Significance"
  ) +
  theme_phi(base_size = 9.5)

fig_png <- file.path(opts$output_dir, "longitudinal_lmm_overview.png")
fig_list <- list(overview = fig_png)
if (requireNamespace("patchwork", quietly = TRUE)) {
  comb_p <- patchwork::wrap_plots(p_traj, p_forest, widths = c(1.15, 1.0))
  save_ggplot(comb_p, fig_png, width = 12.8, height = 5.4, dpi = 300)
} else {
  save_ggplot(p_traj, fig_png, width = 7.8, height = 5.4, dpi = 300)
  fig_for <- file.path(opts$output_dir, "longitudinal_lmm_contrasts.png")
  save_ggplot(p_forest, fig_for, width = 7.4, height = 5.2, dpi = 300)
  write_artifact(fig_for, tool = "clin_longitudinal_lmm.R", title = "Visit-Specific Treatment Contrasts", inputs = c(opts$input))
  fig_list$contrasts <- fig_for
}

write_artifact(fix_tsv, tool = "clin_longitudinal_lmm.R", title = "LMM Fixed Effects Table", inputs = c(opts$input))
write_artifact(con_tsv, tool = "clin_longitudinal_lmm.R", title = "LMM Visit Contrasts Table", inputs = c(opts$input))
write_artifact(sum_tsv, tool = "clin_longitudinal_lmm.R", title = "LMM Model Summary & ICC", inputs = c(opts$input))
write_artifact(fig_png, tool = "clin_longitudinal_lmm.R", title = "Longitudinal LMM Overview", inputs = c(opts$input))

emit(list(
  tool = "clin_longitudinal_lmm.R",
  input = opts$input,
  outcome = opts$outcome_col,
  group_col = opts$group_col,
  case = case_lvl,
  control = ctrl_lvl,
  time_col = opts$time_col,
  time_mode = t_mode,
  random_slope = used_random_slope,
  covariates = as.list(kept_covs),
  n_subjects = n_subjects,
  n_observations = n_obs,
  icc = round(icc, 4),
  interaction_lrt_stat = round(lrt_stat, 4),
  interaction_lrt_df = lrt_df,
  interaction_lrt_pvalue = lrt_pval,
  visit_contrasts = contrast_df,
  warnings = as.list(warnings_list),
  tables = list(
    fixed_effects = fix_tsv,
    visit_contrasts = con_tsv,
    model_summary = sum_tsv
  ),
  figures = fig_list
))
