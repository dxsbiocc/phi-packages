#!/usr/bin/env Rscript
# clin_lasso_cox.R — Cross-validated LASSO / Elastic-Net Penalized Cox Regression (glmnet)
# High-dimensional survival biomarker/gene signature selection, out-of-fold C-index optimism check,
# risk-score export (consumable by clin_km.R / clin_time_roc.R / clin_nomogram.R), and 3-panel plot.

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
})

source(file.path(
  dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1L])),
  "..", "..", "..", "lib", "_common.R"
))

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE,
       help = "Clinical dataset TSV/CSV containing survival time, event, and optional features"),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE,
       help = "Survival follow-up time column (positive numeric)"),
  list(flag = "--event_col", dest = "event_col", type = "character", required = TRUE,
       help = "Survival event indicator column (0/1 or Alive/Dead)"),
  list(flag = "--matrix", dest = "matrix", type = "character", default = NULL,
       help = "Optional feature x sample molecular matrix TSV/CSV to merge via sample_col"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in clinical table (default: first column)"),
  list(flag = "--features", dest = "features", type = "character", multi = TRUE, default = NULL,
       help = "Candidate feature/predictor columns (omit to use all features from --matrix)"),
  list(flag = "--alpha", dest = "alpha", type = "double", default = 1.0,
       help = "Elastic-Net mixing parameter: 1.0=LASSO (default), 0.0=Ridge, 0<alpha<1=Elastic-Net"),
  list(flag = "--lambda_rule", dest = "lambda_rule", type = "character", default = "lambda.min",
       help = "Penalty selection rule: lambda.min (default) or lambda.1se"),
  list(flag = "--n_folds", dest = "n_folds", type = "integer", default = 10L,
       help = "Stratified cross-validation folds (default 10, clamped to [3, min(10, n_events)])"),
  list(flag = "--screen_top_n", dest = "screen_top_n", type = "integer", default = NA_integer_,
       help = "Optional univariate Cox pre-screening cap for ultra-wide matrices (default: disabled)"),
  list(flag = "--standardize", dest = "standardize", type = "logical", default = TRUE,
       help = "Standardize features internally inside glmnet (default true)"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L,
       help = "Random seed for stratified CV folds (default 42)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory")
), description = "Cross-validated LASSO / Elastic-Net Cox regression for high-dimensional survival signature selection.")

# --- Validate arguments -----------------------------------------------------

if (is.null(opts$alpha) || is.na(opts$alpha) || !is.finite(opts$alpha) || opts$alpha < 0 || opts$alpha > 1) {
  fail("--alpha must be a finite number in [0, 1].")
}
lam_rule <- tolower(trimws(as.character(opts$lambda_rule)))
if (!(lam_rule %in% c("lambda.min", "lambda.1se"))) {
  fail("--lambda_rule must be 'lambda.min' or 'lambda.1se'.")
}
if (is.null(opts$n_folds) || is.na(opts$n_folds) || !is.finite(opts$n_folds) || opts$n_folds < 3L) {
  fail("--n_folds must be an integer >= 3.")
}
if (is.null(opts$seed) || is.na(opts$seed) || !is.finite(opts$seed)) {
  fail("--seed must be a valid integer.")
}
if (!is.na(opts$screen_top_n) && (!is.finite(opts$screen_top_n) || opts$screen_top_n < 2L)) {
  fail("--screen_top_n must be an integer >= 2 when specified.")
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
clin <- read_clinical_table(opts$clinical)

if (!(opts$time_col %in% colnames(clin))) fail(paste0("time_col '", opts$time_col, "' not found in clinical table."))
if (!(opts$event_col %in% colnames(clin))) fail(paste0("event_col '", opts$event_col, "' not found in clinical table."))

scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(clin)[[1L]]
if (!(scol %in% colnames(clin))) fail(paste0("sample_col '", scol, "' not found in clinical table."))

# --- Assemble candidate feature matrix --------------------------------------

has_matrix <- !is.null(opts$matrix) && nzchar(opts$matrix)
req_features <- opts$features

if (!has_matrix && length(req_features) == 0L) {
  fail("Provide either --features (clinical columns) or --matrix (molecular feature x sample matrix).")
}

# Prevent direct survival target or ID leakage in --features
forbidden_feats <- intersect(req_features, c(opts$time_col, opts$event_col, scol))
if (length(forbidden_feats) > 0L) {
  fail(paste0("Target/ID leakage blocked: --features cannot contain time_col, event_col, or sample_col (", paste(forbidden_feats, collapse = ", "), ")."))
}

warnings_list <- character(0)

# Build initial survival frame aligned to clinical rows
clin_ids <- trimws(as.character(clin[[scol]]))
if (any(is.na(clin_ids) | !nzchar(clin_ids))) {
  fail(paste0("Missing or blank sample IDs detected in sample_col '", scol, "'. Clean sample IDs before modeling."))
}
if (any(duplicated(clin_ids))) {
  fail(paste0("Duplicate sample IDs detected in sample_col '", scol, "'. Deduplicate before modeling."))
}

time_vec <- suppressWarnings(as.numeric(clin[[opts$time_col]]))
event_vec <- normalize_event(clin[[opts$event_col]])

valid_surv <- is.finite(time_vec) & time_vec > 0 & !is.na(event_vec) & (event_vec %in% c(0L, 1L))
n_dropped_surv <- sum(!valid_surv)
if (n_dropped_surv > 0L) {
  warnings_list <- c(warnings_list, sprintf("Excluded %d sample(s) with non-positive/missing survival time or missing event.", n_dropped_surv))
}

clin_sub <- clin[valid_surv, , drop = FALSE]
sids <- clin_ids[valid_surv]
time_v <- time_vec[valid_surv]
event_v <- event_vec[valid_surv]

# Extract feature columns from clinical table and/or molecular matrix
X_list <- list()
mat_df <- NULL
mat_feat_ids <- NULL
mat_vals <- NULL

if (has_matrix) {
  if (!file.exists(opts$matrix)) fail(paste0("Molecular matrix file not found: ", opts$matrix))
  mat_df <- read_clinical_table(opts$matrix)
  if (ncol(mat_df) < 2L) fail("Molecular matrix must have feature ID column + >= 1 sample columns.")
  raw_feat_ids <- trimws(as.character(mat_df[[1L]]))
  if (any(is.na(raw_feat_ids) | !nzchar(raw_feat_ids))) {
    fail("Molecular matrix contains missing or blank feature IDs in column 1.")
  }
  mat_feat_ids <- make.unique(raw_feat_ids)
  mat_sample_cols <- trimws(colnames(mat_df)[-1L])
  if (any(duplicated(mat_sample_cols))) {
    fail("Duplicate sample column names detected in molecular matrix. Deduplicate sample columns before modeling.")
  }
  colnames(mat_df)[-1L] <- mat_sample_cols
  shared_s <- intersect(sids, mat_sample_cols)
  if (length(shared_s) < 20L) {
    fail(paste0("Fewer than 20 overlapping valid survival samples between clinical table and molecular matrix (found ", length(shared_s), ")."))
  }
  keep_idx <- match(shared_s, sids)
  clin_sub <- clin_sub[keep_idx, , drop = FALSE]
  sids <- shared_s
  time_v <- time_v[keep_idx]
  event_v <- event_v[keep_idx]

  # Subset matrix columns to aligned samples (preserving exact numeric matrix)
  mat_sub_cols <- mat_df[, shared_s, drop = FALSE]
  mat_num <- matrix(
    suppressWarnings(as.numeric(unlist(mat_sub_cols, use.names = FALSE))),
    nrow = nrow(mat_df),
    ncol = length(shared_s),
    dimnames = list(mat_feat_ids, shared_s)
  )
  mat_vals <- t(mat_num) # samples x features
}

if (length(req_features) == 0L) {
  # Use all features from molecular matrix
  X_mat <- mat_vals
} else {
  for (ft in req_features) {
    if (ft %in% colnames(clin_sub)) {
      v <- suppressWarnings(as.numeric(clin_sub[[ft]]))
      if (all(is.na(v))) {
        fail(paste0("Clinical feature '", ft, "' is non-numeric; encode categorical variables numerically before LASSO-Cox."))
      }
      X_list[[ft]] <- v
    } else if (!is.null(mat_vals) && ft %in% colnames(mat_vals)) {
      X_list[[ft]] <- as.numeric(mat_vals[, ft])
    } else {
      fail(paste0("Requested feature '", ft, "' not found in clinical table", if (has_matrix) " or molecular matrix." else "."))
    }
  }
  X_mat <- do.call(cbind, X_list)
  rownames(X_mat) <- sids
}

n_samples <- nrow(X_mat)
n_events <- sum(event_v == 1L)
if (n_samples < 20L) fail(paste0("LASSO-Cox requires >= 20 valid samples (found ", n_samples, ")."))
if (n_events < 6L) fail(paste0("LASSO-Cox requires >= 6 survival events for stable CV (found ", n_events, ")."))
if (ncol(X_mat) < 2L) fail(paste0("LASSO-Cox requires >= 2 candidate features (found ", ncol(X_mat), ")."))

# --- Feature QC: missingness filter (<20%), median imputation, zero-variance filter ---

n_features_input <- ncol(X_mat)
miss_frac <- colMeans(!is.finite(X_mat))
keep_miss <- miss_frac < 0.20
n_dropped_missing <- sum(!keep_miss)
if (n_dropped_missing > 0L) {
  warnings_list <- c(warnings_list, sprintf("Dropped %d feature(s) with >= 20%% missing/non-finite values.", n_dropped_missing))
}
X_mat <- X_mat[, keep_miss, drop = FALSE]
if (ncol(X_mat) < 2L) fail("Fewer than 2 candidate features remained after missingness filtering (<20%).")

# Median-impute remaining sparse NAs per feature
n_imputed_cells <- sum(!is.finite(X_mat))
if (n_imputed_cells > 0L) {
  for (j in seq_len(ncol(X_mat))) {
    bad <- !is.finite(X_mat[, j])
    if (any(bad)) {
      med_j <- stats::median(X_mat[!bad, j])
      X_mat[bad, j] <- med_j
    }
  }
}

# Remove zero / near-zero variance features
col_sds <- apply(X_mat, 2L, stats::sd)
keep_var <- is.finite(col_sds) & col_sds > 1e-10
n_dropped_zero_var <- sum(!keep_var)
if (n_dropped_zero_var > 0L) {
  warnings_list <- c(warnings_list, sprintf("Dropped %d constant/zero-variance feature(s).", n_dropped_zero_var))
}
X_mat <- X_mat[, keep_var, drop = FALSE]
col_sds <- col_sds[keep_var]
if (ncol(X_mat) < 2L) fail("Fewer than 2 variable features remained after zero-variance filtering.")

# --- Optional univariate Cox pre-screening for ultra-wide matrices ----------

y_surv <- survival::Surv(time_v, event_v)

fit_univariate_cox <- function(vec, y_s) {
  res <- tryCatch({
    f <- survival::coxph(y_s ~ vec, ties = "efron")
    sm <- summary(f)$coefficients
    ci <- summary(f)$conf.int
    c(hr = unname(ci[1L, "exp(coef)"]),
      ci_low = unname(ci[1L, "lower .95"]),
      ci_high = unname(ci[1L, "upper .95"]),
      pval = unname(sm[1L, "Pr(>|z|)"]))
  }, error = function(e) c(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pval = NA_real_))
  res
}

prescreened <- FALSE
if (!is.na(opts$screen_top_n) && ncol(X_mat) > opts$screen_top_n) {
  prescreened <- TRUE
  warnings_list <- c(
    warnings_list,
    sprintf("Applied univariate Cox pre-screening to top %d of %d features; out-of-fold CV C-index may carry slight selection optimism.", opts$screen_top_n, ncol(X_mat))
  )
  uni_p <- vapply(seq_len(ncol(X_mat)), function(j) fit_univariate_cox(X_mat[, j], y_surv)[["pval"]], numeric(1L))
  uni_p[!is.finite(uni_p)] <- 1.0
  top_idx <- order(uni_p, decreasing = FALSE)[seq_len(opts$screen_top_n)]
  X_mat <- X_mat[, top_idx, drop = FALSE]
  col_sds <- col_sds[top_idx]
}

n_features_modeled <- ncol(X_mat)

# --- Stratified fold assignment by event status -----------------------------

set.seed(as.integer(opts$seed))
n_folds_eff <- max(3L, min(as.integer(opts$n_folds), 10L, as.integer(n_events)))
if (n_folds_eff < as.integer(opts$n_folds)) {
  warnings_list <- c(warnings_list, sprintf("Clamped n_folds from %d to %d based on n_events = %d.", opts$n_folds, n_folds_eff, n_events))
}

foldid <- integer(n_samples)
ev_idx <- which(event_v == 1L)
ce_idx <- which(event_v == 0L)
foldid[ev_idx] <- rep(seq_len(n_folds_eff), length.out = length(ev_idx))[sample.int(length(ev_idx))]
if (length(ce_idx) > 0L) {
  foldid[ce_idx] <- rep(seq_len(n_folds_eff), length.out = length(ce_idx))[sample.int(length(ce_idx))]
}

# --- Fit cross-validated penalized Cox model (glmnet) -----------------------

cv_fit <- tryCatch(
  glmnet::cv.glmnet(
    x = X_mat,
    y = y_surv,
    family = "cox",
    alpha = opts$alpha,
    foldid = foldid,
    standardize = isTRUE(opts$standardize),
    type.measure = "deviance",
    keep = TRUE
  ),
  error = function(e) fail(paste0("glmnet::cv.glmnet(family='cox') failed: ", conditionMessage(e)))
)

lam_min <- as.numeric(cv_fit$lambda.min)
lam_1se <- as.numeric(cv_fit$lambda.1se)
lam_used <- if (lam_rule == "lambda.1se") lam_1se else lam_min
lam_rule_used <- lam_rule

extract_coefs <- function(fit_obj, s_val) {
  cm <- as.matrix(stats::coef(fit_obj, s = s_val))
  v <- as.numeric(cm[, 1L])
  names(v) <- rownames(cm)
  v
}

coef_vec <- extract_coefs(cv_fit, lam_used)
nz_idx <- which(is.finite(coef_vec) & abs(coef_vec) > 1e-8)

if (length(nz_idx) == 0L && lam_rule == "lambda.1se") {
  coef_min <- extract_coefs(cv_fit, lam_min)
  nz_min <- which(is.finite(coef_min) & abs(coef_min) > 1e-8)
  if (length(nz_min) > 0L) {
    warnings_list <- c(warnings_list, "lambda.1se selected 0 features; fell back to lambda.min.")
    lam_used <- lam_min
    lam_rule_used <- "lambda.min (fallback from lambda.1se)"
    coef_vec <- coef_min
    nz_idx <- nz_min
  }
}

if (length(nz_idx) == 0L) {
  warnings_list <- c(warnings_list, "No features had non-zero penalized coefficients at lambda.min; survival signal may be weak or null.")
}

# --- Build selected feature table with univariate Cox context ---------------

if (length(nz_idx) > 0L) {
  sel_names <- names(coef_vec)[nz_idx]
  sel_coefs <- unname(coef_vec[nz_idx])
  sel_sds <- unname(col_sds[sel_names])
  sel_std <- sel_coefs * sel_sds
  uni_mat <- t(vapply(sel_names, function(nm) fit_univariate_cox(X_mat[, nm], y_surv), numeric(4L)))
  # Calibrate BH-FDR against the full modeled candidate space (n_features_modeled)
  uni_fdr <- stats::p.adjust(uni_mat[, "pval"], method = "BH", n = n_features_modeled)
  feat_df <- data.frame(
    feature = sel_names,
    coef = round(sel_coefs, 6),
    coef_std = round(sel_std, 6),
    penalized_hr = round(exp(sel_coefs), 4),
    direction = ifelse(sel_coefs > 0, "Risk", "Protective"),
    univariate_hr = round(uni_mat[, "hr"], 4),
    univariate_ci_low = round(uni_mat[, "ci_low"], 4),
    univariate_ci_high = round(uni_mat[, "ci_high"], 4),
    univariate_pvalue = signif(uni_mat[, "pval"], 4),
    univariate_fdr = signif(uni_fdr, 4),
    stringsAsFactors = FALSE
  )
  feat_df <- feat_df[order(abs(feat_df$coef_std), decreasing = TRUE), , drop = FALSE]
  rownames(feat_df) <- NULL
} else {
  feat_df <- data.frame(
    feature = character(0), coef = numeric(0), coef_std = numeric(0),
    penalized_hr = numeric(0), direction = character(0),
    univariate_hr = numeric(0), univariate_ci_low = numeric(0),
    univariate_ci_high = numeric(0), univariate_pvalue = numeric(0),
    univariate_fdr = numeric(0), stringsAsFactors = FALSE
  )
}

# --- Compute risk scores, apparent & CV Harrell C-index, and KM log-rank ----

risk_score <- as.numeric(stats::predict(cv_fit, newx = X_mat, s = lam_used, type = "link"))

# Extract out-of-fold linear predictor from fit.preval at closest lambda index
lam_idx <- which.min(abs(cv_fit$lambda - lam_used))
cv_risk_score <- if (!is.null(cv_fit$fit.preval) && ncol(cv_fit$fit.preval) >= lam_idx) {
  as.numeric(cv_fit$fit.preval[, lam_idx])
} else {
  rep(NA_real_, n_samples)
}

calc_c_index <- function(y_s, score_vec) {
  ok <- is.finite(score_vec)
  if (sum(ok) < 10L || sum(ok) < 0.5 * length(score_vec) || sum(y_s[ok, 2L] == 1) < 3L) {
    return(list(c_index = NA_real_, se = NA_real_))
  }
  if (stats::sd(score_vec[ok]) < 1e-12) {
    return(list(c_index = 0.5, se = NA_real_))
  }
  cc <- tryCatch(survival::concordance(y_s[ok] ~ I(-score_vec[ok])), error = function(e) NULL)
  if (is.null(cc)) return(list(c_index = NA_real_, se = NA_real_))
  list(c_index = round(as.numeric(cc$concordance), 4), se = round(sqrt(as.numeric(cc$var)), 4))
}

app_c <- calc_c_index(y_surv, risk_score)
cv_c <- calc_c_index(y_surv, cv_risk_score)

risk_cutoff <- NA_real_
risk_group <- rep(NA_character_, n_samples)
logrank_p <- NA_real_
logrank_chisq <- NA_real_
km_fit <- NULL

if (stats::sd(risk_score) > 1e-12) {
  risk_cutoff <- stats::median(risk_score)
  risk_group <- ifelse(risk_score >= risk_cutoff, "High", "Low")
  if (length(unique(risk_group)) < 2L) {
    risk_group <- ifelse(risk_score > risk_cutoff, "High", "Low")
  }
  if (length(unique(risk_group)) == 2L) {
    sd_res <- tryCatch(survival::survdiff(y_surv ~ risk_group), error = function(e) NULL)
    if (!is.null(sd_res)) {
      logrank_chisq <- round(as.numeric(sd_res$chisq), 4)
      logrank_p <- signif(stats::pchisq(sd_res$chisq, df = 1L, lower.tail = FALSE), 4)
    }
    km_fit <- survival::survfit(y_surv ~ risk_group)
  }
}

# Export risk scores table (directly compatible with clin_km.R, clin_time_roc.R, clin_nomogram.R)
scores_df <- data.frame(
  sample_id = sids,
  time = time_v,
  event = event_v,
  risk_score = round(risk_score, 6),
  cv_risk_score = round(cv_risk_score, 6),
  risk_group = risk_group,
  stringsAsFactors = FALSE
)
colnames(scores_df)[1:3] <- c(scol, opts$time_col, opts$event_col)

feat_tsv <- file.path(opts$output_dir, "lasso_cox_features.tsv")
scores_tsv <- file.path(opts$output_dir, "lasso_cox_risk_scores.tsv")
write_tsv(feat_df, feat_tsv)
write_tsv(scores_df, scores_tsv)

# --- Publication-grade multi-panel figure -----------------------------------

cv_df <- data.frame(
  log_lambda = log(cv_fit$lambda),
  cvm = as.numeric(cv_fit$cvm),
  cvup = as.numeric(cv_fit$cvup),
  cvlo = as.numeric(cv_fit$cvlo),
  nzero = as.integer(cv_fit$nzero)
)

# Select ~6 evenly spaced labels for top non-zero feature count annotation
lbl_idx <- unique(round(seq(1L, nrow(cv_df), length.out = min(6L, nrow(cv_df)))))
lbl_df <- cv_df[lbl_idx, , drop = FALSE]
y_top <- max(cv_df$cvup, na.rm = TRUE)
y_span <- max(cv_df$cvup, na.rm = TRUE) - min(cv_df$cvlo, na.rm = TRUE)
if (!is.finite(y_span) || y_span <= 0) y_span <- 1

p_cv <- ggplot(cv_df, aes(x = log_lambda, y = cvm)) +
  geom_errorbar(aes(ymin = cvlo, ymax = cvup), color = "#94a3b8", width = 0.04, linewidth = 0.35) +
  geom_point(color = "#cc503e", size = 1.6) +
  geom_vline(xintercept = log(lam_min), linetype = "dashed", color = "#1d6996", linewidth = 0.7) +
  geom_vline(xintercept = log(lam_1se), linetype = "dotted", color = "#0f8554", linewidth = 0.7) +
  geom_text(data = lbl_df, aes(x = log_lambda, y = y_top + 0.06 * y_span, label = nzero),
            size = 2.8, color = "#334155") +
  labs(
    title = sprintf("A. %d-Fold CV Partial Likelihood Deviance", n_folds_eff),
    subtitle = sprintf("alpha = %.2f | lambda.min = %.4g (%d feats) | lambda.1se = %.4g",
                       opts$alpha, lam_min, sum(abs(extract_coefs(cv_fit, lam_min)) > 1e-8), lam_1se),
    x = "log(Lambda)",
    y = "Partial Likelihood Deviance"
  ) +
  theme_phi(base_size = 10)

if (nrow(feat_df) > 0L) {
  plot_feat <- head(feat_df, 20L)
  plot_feat$feature <- factor(plot_feat$feature, levels = rev(plot_feat$feature))
  p_coef <- ggplot(plot_feat, aes(x = feature, y = coef_std, fill = direction)) +
    geom_col(width = 0.68, color = "black", linewidth = 0.25) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "#1e293b") +
    coord_flip() +
    scale_fill_manual(values = c("Risk" = "#cc503e", "Protective" = "#1d6996"), name = "Effect") +
    labs(
      title = sprintf("B. Selected Features (n = %d%s)", nrow(feat_df),
                      if (nrow(feat_df) > 20L) ", top 20 shown" else ""),
      subtitle = sprintf("Rule: %s | Standardized penalized log-HR", lam_rule_used),
      x = NULL,
      y = "Standardized Coefficient (beta * SD)"
    ) +
    theme_phi(base_size = 10) +
    theme(legend.position = "bottom")
} else {
  p_coef <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "No non-zero features selected\nat lambda.min / lambda.1se",
             size = 4, color = "#475569") +
    xlim(0, 1) + ylim(0, 1) +
    labs(title = "B. Selected Features (n = 0)", x = NULL, y = NULL) +
    theme_void()
}

if (!is.null(km_fit)) {
  strata_names <- names(km_fit$strata)
  km_rows <- list()
  offset <- 0L
  for (i in seq_along(strata_names)) {
    cnt <- km_fit$strata[[i]]
    idx <- seq.int(offset + 1L, offset + cnt)
    grp_lbl <- sub("^risk_group=", "", strata_names[[i]])
    lo_v <- km_fit$lower[idx]
    hi_v <- km_fit$upper[idx]
    sv_v <- km_fit$surv[idx]
    lo_v[!is.finite(lo_v)] <- sv_v[!is.finite(lo_v)]
    hi_v[!is.finite(hi_v)] <- sv_v[!is.finite(hi_v)]
    km_rows[[i]] <- data.frame(
      time = c(0, km_fit$time[idx]),
      surv = c(1, sv_v),
      lower = c(1, pmax(0, lo_v)),
      upper = c(1, pmin(1, hi_v)),
      group = grp_lbl,
      stringsAsFactors = FALSE
    )
    offset <- offset + cnt
  }
  km_df <- do.call(rbind, km_rows)
  p_km <- ggplot(km_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA, stat = "identity") +
    geom_step(linewidth = 0.95) +
    scale_color_manual(values = c("High" = "#cc503e", "Low" = "#1d6996"), name = "Risk Group") +
    scale_fill_manual(values = c("High" = "#cc503e", "Low" = "#1d6996"), guide = "none") +
    scale_y_continuous(limits = c(0, 1.02)) +
    labs(
      title = "C. Risk-Score Survival Stratification",
      subtitle = sprintf("Log-rank p = %s | Apparent C = %.3f | CV C = %s",
                         formatC(logrank_p, format = "g", digits = 3),
                         app_c$c_index,
                         if (is.finite(cv_c$c_index)) sprintf("%.3f", cv_c$c_index) else "NA"),
      x = sprintf("Follow-up Time (%s)", infer_time_unit(time_v)),
      y = "Survival Probability"
    ) +
    theme_phi(base_size = 10) +
    theme(legend.position = "bottom")

  p_all <- (p_cv | p_coef | p_km) + plot_layout(widths = c(1.05, 1.0, 1.05))
  fig_w <- 14.2
} else {
  p_all <- (p_cv | p_coef) + plot_layout(widths = c(1.1, 1.0))
  fig_w <- 10.5
}

fig_png <- file.path(opts$output_dir, "clin_lasso_cox.png")
save_ggplot(p_all, fig_png, width = fig_w, height = 5.0, dpi = 300)

inputs_vec <- c(opts$clinical, if (has_matrix) opts$matrix else NULL)
artifacts <- list(
  features_tsv = write_artifact(
    feat_tsv, tool = "clin_lasso_cox.R", title = "LASSO-Cox Selected Biomarker Signature",
    inputs = inputs_vec
  ),
  risk_scores_tsv = write_artifact(
    scores_tsv, tool = "clin_lasso_cox.R", title = "Sample-Level LASSO-Cox Risk Scores",
    inputs = inputs_vec
  ),
  lasso_cox_png = write_artifact(
    fig_png, tool = "clin_lasso_cox.R", title = "LASSO-Cox CV Path, Selected Coefficients & Risk Stratification",
    inputs = inputs_vec
  )
)

emit(list(
  tool = "clin_lasso_cox.R",
  n_samples = n_samples,
  n_events = n_events,
  time_unit_inferred = infer_time_unit(time_v),
  n_features_input = n_features_input,
  n_features_dropped_missing = n_dropped_missing,
  n_features_dropped_zero_var = n_dropped_zero_var,
  n_imputed_cells = n_imputed_cells,
  prescreened = prescreened,
  n_features_modeled = n_features_modeled,
  alpha = opts$alpha,
  n_folds = n_folds_eff,
  lambda_rule_requested = lam_rule,
  lambda_rule_used = lam_rule_used,
  lambda_min = signif(lam_min, 5),
  lambda_1se = signif(lam_1se, 5),
  lambda_used = signif(lam_used, 5),
  n_selected_features = nrow(feat_df),
  selected_features = as.list(head(feat_df$feature, 30L)),
  apparent_c_index = app_c$c_index,
  apparent_c_index_se = app_c$se,
  cv_c_index = cv_c$c_index,
  cv_c_index_se = cv_c$se,
  risk_cutoff_median = if (is.finite(risk_cutoff)) round(risk_cutoff, 6) else NULL,
  high_vs_low_logrank_chisq = logrank_chisq,
  high_vs_low_logrank_pvalue = logrank_p,
  warnings = as.list(warnings_list),
  artifacts = artifacts
))
