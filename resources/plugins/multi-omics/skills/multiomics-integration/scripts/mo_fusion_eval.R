#!/usr/bin/env Rscript
# Multi-Omics Fusion Benchmark & Incremental Predictive Value Evaluation
#
# Methodological references:
#   - Rappoport N & Shamir R (2018) Nucleic Acids Res. 46(20):10546-10562
#     (multi-omics integration benchmark design and single-vs-fusion evaluation).
#   - Singh A et al. (2019) Bioinformatics 35(17):3055-3062
#     (supervised multi-omics predictive modeling framework).
#   - Friedman J, Hastie T & Tibshirani R (2010) J. Stat. Softw. 33(1):1-22
#     (L2 ridge-penalized linear and logistic regression).
#   - DeLong ER, DeLong DM & Clarke-Pearson DL (1988) Biometrics 44(3):837-845
#     (nonparametric paired comparison of correlated ROC-AUC curves).

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
})

.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(fa) == 0L) return(getwd())
  normalizePath(dirname(fa[[1L]]), winslash = "/", mustWork = FALSE)
}
.common_candidates <- c(
  file.path(.script_dir(), "..", "..", "..", "lib", "_common.R"),
  file.path(.script_dir(), "_common.R")
)
.common_path <- .common_candidates[file.exists(.common_candidates)][1L]
if (is.na(.common_path)) stop("Cannot locate multi-omics/lib/_common.R")
source(.common_path, local = FALSE)

opts <- parse_cli(list(
  list(flag = "--matrices", dest = "matrices", type = "character", default = NULL,
       help = "Comma-separated named matrices (name=path,name2=path2)."),
  list(flag = "--transforms", dest = "transforms", type = "character", default = NULL,
       help = "Optional per-modality transforms (e.g. rna=zscore,microbiome=clr)."),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV containing outcome column."),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata (default sample)."),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", default = NULL,
       help = "Outcome column in metadata (binary class or continuous numeric trait)."),
  list(flag = "--task", dest = "task", type = "character", default = "auto",
       help = "Prediction task: auto (default), binary, or continuous."),
  list(flag = "--positive_class", dest = "positive_class", type = "character", default = NULL,
       help = "Optional positive class label for binary classification."),
  list(flag = "--folds", dest = "folds", type = "integer", default = 5L,
       help = "Number of cross-validation folds (default 5)."),
  list(flag = "--repeats", dest = "repeats", type = "integer", default = 5L,
       help = "Number of repeated CV splits (default 5)."),
  list(flag = "--max_features", dest = "max_features", type = "integer", default = 500L,
       help = "Top variable features per modality selected inside each training fold (default 500)."),
  list(flag = "--lambda_grid", dest = "lambda_grid", type = "character", default = "0.1,1,10,100",
       help = "Comma-separated L2 ridge penalty grid (default 0.1,1,10,100)."),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L,
       help = "Random seed (default 42)."),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/fusion_eval",
       help = "Output directory.")
), description = "Multi-omics fusion benchmark (Single vs Early vs Late stacking) with zero-leakage CV.")

if (is.null(opts$matrices) || !nzchar(opts$matrices)) fail("Missing required option: --matrices")
if (is.null(opts$metadata) || !nzchar(opts$metadata)) fail("Missing required option: --metadata")
if (is.null(opts$outcome_col) || !nzchar(opts$outcome_col)) fail("Missing required option: --outcome_col")
if (is.na(opts$folds) || opts$folds < 2L) fail("--folds must be >= 2.")
if (is.na(opts$repeats) || opts$repeats < 1L) fail("--repeats must be >= 1.")
if (is.na(opts$max_features) || opts$max_features < 2L) fail("--max_features must be >= 2.")

lambda_grid <- suppressWarnings(as.numeric(split_csv_arg(opts$lambda_grid)))
lambda_grid <- lambda_grid[is.finite(lambda_grid) & lambda_grid > 0]
if (length(lambda_grid) == 0L) fail("--lambda_grid must contain positive numeric values.")

# Parse transforms
tr_map <- list()
if (!is.null(opts$transforms) && nzchar(opts$transforms)) {
  for (it in split_csv_arg(opts$transforms)) {
    pos <- regexpr("=", it, fixed = TRUE)[[1L]]
    if (pos > 1L) {
      tr_map[[trimws(substr(it, 1L, pos - 1L))]] <- trimws(substr(it, pos + 1L, nchar(it)))
    }
  }
}

# 1. Load matrices and metadata
mat_paths <- parse_named_matrices(opts$matrices)
mod_names <- names(mat_paths)
raw_mats <- list()
for (nm in mod_names) {
  m <- read_matrix_table(mat_paths[[nm]])
  tr <- if (!is.null(tr_map[[nm]])) tr_map[[nm]] else "none"
  # Apply row-independent transforms (log2p1, clr) safely before CV; zscore is always done inside each fold
  if (tolower(tr) %in% c("log2p1", "clr")) {
    m <- transform_matrix(m, tr)
  }
  raw_mats[[nm]] <- m
}

meta <- load_metadata(opts$metadata, sample_col = opts$sample_col)
if (!(opts$outcome_col %in% colnames(meta))) {
  fail(paste0("Outcome column '", opts$outcome_col, "' not found in metadata."))
}

shared <- Reduce(intersect, c(lapply(raw_mats, colnames), list(rownames(meta))))
if (length(shared) < 10L) {
  fail(paste0("Need at least 10 shared samples across all modalities and metadata (found ", length(shared), ")."))
}

y_raw <- meta[shared, opts$outcome_col]
valid_y <- !is.na(y_raw) & nzchar(trimws(as.character(y_raw)))
shared <- shared[valid_y]
y_raw <- y_raw[valid_y]
if (length(shared) < 10L) fail("Fewer than 10 samples have non-missing outcome values.")

# Determine task type
task_req <- tolower(trimws(opts$task))
if (!(task_req %in% c("auto", "binary", "continuous"))) fail("--task must be auto, binary, or continuous.")
y_num <- suppressWarnings(as.numeric(as.character(y_raw)))
all_numeric <- all(is.finite(y_num))
uniq_vals <- unique(as.character(y_raw))

if (task_req == "auto") {
  task <- if (length(uniq_vals) == 2L) "binary" else if (all_numeric && length(uniq_vals) > 2L) "continuous" else {
    fail(paste0("Outcome column has ", length(uniq_vals), " non-numeric levels; binary classification requires exactly 2 levels."))
  }
} else {
  task <- task_req
}

pos_class <- NULL
neg_class <- NULL
if (task == "binary") {
  if (length(uniq_vals) != 2L) fail(paste0("Binary task requires exactly 2 classes (found ", length(uniq_vals), ")."))
  if (!is.null(opts$positive_class) && nzchar(opts$positive_class)) {
    if (!(opts$positive_class %in% uniq_vals)) {
      fail(paste0("--positive_class '", opts$positive_class, "' not in outcome classes: ", paste(uniq_vals, collapse = ", ")))
    }
    pos_class <- opts$positive_class
  } else {
    pos_class <- sort(uniq_vals)[2L]
  }
  neg_class <- setdiff(uniq_vals, pos_class)[1L]
  y <- as.numeric(as.character(y_raw) == pos_class)
  min_cls <- min(sum(y == 1), sum(y == 0))
  if (min_cls < 4L) fail(paste0("Minority class has only ", min_cls, " samples (need >= 4 for stratified CV)."))
  folds_eff <- min(as.integer(opts$folds), min_cls)
} else {
  if (!all_numeric) fail("Continuous task requires numeric outcome values.")
  y <- y_num
  if (stats::sd(y) <= 1e-12) fail("Continuous outcome has zero variance.")
  folds_eff <- min(as.integer(opts$folds), floor(length(y) / 2L))
}

# Align matrices (samples x features)
X_list <- lapply(raw_mats, function(m) t(m[, shared, drop = FALSE]))
n_samp <- length(shared)

# 2. Pure-R Zero-Leakage Preprocessing + Exact SVD Ridge Solvers
prep_block_fold <- function(X_tr, X_te, max_f) {
  # Training-only median imputation
  p <- ncol(X_tr)
  meds <- apply(X_tr, 2L, stats::median, na.rm = TRUE)
  meds[!is.finite(meds)] <- 0
  if (anyNA(X_tr)) {
    for (j in which(colSums(!is.finite(X_tr)) > 0L)) {
      X_tr[!is.finite(X_tr[, j]), j] <- meds[j]
    }
  }
  if (anyNA(X_te)) {
    for (j in which(colSums(!is.finite(X_te)) > 0L)) {
      X_te[!is.finite(X_te[, j]), j] <- meds[j]
    }
  }
  # Training-only variance filter
  v <- apply(X_tr, 2L, stats::var)
  v[!is.finite(v)] <- 0
  keep <- which(v > 1e-12)
  if (length(keep) == 0L) return(list(tr = matrix(0, nrow(X_tr), 1L), te = matrix(0, nrow(X_te), 1L)))
  if (length(keep) > max_f) {
    keep <- keep[order(v[keep], decreasing = TRUE)[seq_len(max_f)]]
  }
  X_tr <- X_tr[, keep, drop = FALSE]
  X_te <- X_te[, keep, drop = FALSE]
  mu <- colMeans(X_tr)
  sdv <- apply(X_tr, 2L, stats::sd)
  sdv[!is.finite(sdv) | sdv <= 1e-12] <- 1
  X_tr <- sweep(sweep(X_tr, 2L, mu, "-"), 2L, sdv, "/")
  X_te <- sweep(sweep(X_te, 2L, mu, "-"), 2L, sdv, "/")
  # Block-dimension normalization (1/sqrt(p)) for fair multi-block ridge scaling
  sc <- 1 / sqrt(ncol(X_tr))
  list(tr = X_tr * sc, te = X_te * sc)
}

fit_predict_ridge_cont <- function(X_tr, y_tr, X_te, lambdas) {
  y_mu <- mean(y_tr)
  yc <- y_tr - y_mu
  sv <- svd(X_tr)
  d <- sv$d
  keep_d <- d > 1e-10
  if (!any(keep_d)) return(rep(y_mu, nrow(X_te)))
  U <- sv$u[, keep_d, drop = FALSE]
  V <- sv$v[, keep_d, drop = FALSE]
  d <- d[keep_d]
  uty <- as.numeric(crossprod(U, yc))
  n <- length(yc)

  # Select lambda via exact Generalized Cross-Validation (GCV)
  best_lam <- lambdas[1L]
  best_gcv <- Inf
  for (lam in lambdas) {
    shrink <- (d * d) / (d * d + lam)
    yhat <- as.numeric(U %*% (shrink * uty))
    rss <- sum((yc - yhat)^2)
    df_eff <- 1 + sum(shrink)
    denom <- max(1 - df_eff / n, 1e-4)
    gcv <- (rss / n) / (denom * denom)
    if (is.finite(gcv) && gcv < best_gcv) {
      best_gcv <- gcv
      best_lam <- lam
    }
  }
  beta <- as.numeric(V %*% ((d / (d * d + best_lam)) * uty))
  as.numeric(y_mu + X_te %*% beta)
}

fit_predict_ridge_bin_one <- function(X_tr, y_tr, X_te, lam) {
  # Exact L2-penalized logistic regression via IRLS in SVD score space Z = U * diag(d)
  # Penalty on beta = V %*% theta is lam * ||theta||^2 (exact rotational invariance of L2 norm!)
  sv <- svd(X_tr)
  d <- sv$d
  keep_d <- d > 1e-10
  n <- length(y_tr)
  p_bar <- min(max(mean(y_tr), 1e-4), 1 - 1e-4)
  if (!any(keep_d)) return(rep(p_bar, nrow(X_te)))

  U <- sv$u[, keep_d, drop = FALSE]
  V <- sv$v[, keep_d, drop = FALSE]
  d <- d[keep_d]
  Z_tr <- sweep(U, 2L, d, "*")
  Z_te <- X_te %*% V
  r <- length(d)

  # Parameters: [intercept, theta_1..theta_r]
  w_vec <- c(log(p_bar / (1 - p_bar)), rep(0, r))
  Z_aug <- cbind(1, Z_tr)
  pen_diag <- c(1e-6, rep(lam, r))

  for (iter in seq_len(25L)) {
    eta <- as.numeric(Z_aug %*% w_vec)
    eta <- pmin(pmax(eta, -30), 30)
    pr <- 1 / (1 + exp(-eta))
    wt <- pmax(pr * (1 - pr), 1e-6)
    grad <- as.numeric(crossprod(Z_aug, y_tr - pr)) - pen_diag * w_vec
    H <- crossprod(Z_aug * sqrt(wt)) + diag(pen_diag, nrow = r + 1L)
    step <- tryCatch(solve(H, grad), error = function(e) NULL)
    if (is.null(step)) break
    w_new <- w_vec + step
    if (max(abs(step)) < 1e-6) {
      w_vec <- w_new
      break
    }
    w_vec <- w_new
  }
  eta_te <- as.numeric(w_vec[1L] + Z_te %*% w_vec[-1L])
  eta_te <- pmin(pmax(eta_te, -30), 30)
  beta_orig <- as.numeric(V %*% w_vec[-1L])
  list(pred = 1 / (1 + exp(-eta_te)), coef = beta_orig)
}

fit_predict_ridge_bin <- function(X_tr, y_tr, X_te, lambdas, inner_f = NULL) {
  n <- length(y_tr)
  if (is.null(inner_f)) {
    idx1 <- which(y_tr == 1)
    idx0 <- which(y_tr == 0)
    k_in <- min(3L, length(idx1), length(idx0))
    inner_f <- integer(n)
    if (k_in >= 2L) {
      inner_f[idx1] <- rep(seq_len(k_in), length.out = length(idx1))
      inner_f[idx0] <- rep(seq_len(k_in), length.out = length(idx0))
    } else {
      inner_f[] <- 1L
    }
  }
  k_in <- max(inner_f)
  if (length(lambdas) == 1L || k_in < 2L) {
    fit <- fit_predict_ridge_bin_one(X_tr, y_tr, X_te, lambdas[1L])
    pr_oof <- rep(mean(y_tr), n)
    if (k_in >= 2L) {
      for (fk in seq_len(k_in)) {
        tr_i <- which(inner_f != fk); va_i <- which(inner_f == fk)
        pr_oof[va_i] <- fit_predict_ridge_bin_one(X_tr[tr_i, , drop = FALSE], y_tr[tr_i], X_tr[va_i, , drop = FALSE], lambdas[1L])$pred
      }
    }
    return(list(pred = fit$pred, tr_oof = pr_oof, best_lam = lambdas[1L], coef = fit$coef))
  }
  best_lam <- lambdas[1L]
  best_loss <- Inf
  best_oof <- rep(mean(y_tr), n)
  for (lam in lambdas) {
    pr_oof <- numeric(n)
    for (fk in seq_len(k_in)) {
      tr_i <- which(inner_f != fk)
      va_i <- which(inner_f == fk)
      pr_oof[va_i] <- fit_predict_ridge_bin_one(X_tr[tr_i, , drop = FALSE], y_tr[tr_i], X_tr[va_i, , drop = FALSE], lam)$pred
    }
    pr_c <- pmin(pmax(pr_oof, 1e-6), 1 - 1e-6)
    loss <- -mean(y_tr * log(pr_c) + (1 - y_tr) * log(1 - pr_c))
    if (is.finite(loss) && loss < best_loss) {
      best_loss <- loss
      best_lam <- lam
      best_oof <- pr_oof
    }
  }
  fit <- fit_predict_ridge_bin_one(X_tr, y_tr, X_te, best_lam)
  list(pred = fit$pred, tr_oof = best_oof, best_lam = best_lam, coef = fit$coef)
}

# 3. Metrics & Exact Paired DeLong Test (DeLong et al. 1988)
calc_auc <- function(y_true, scores) {
  pos <- scores[y_true == 1]
  neg <- scores[y_true == 0]
  if (length(pos) == 0L || length(neg) == 0L) return(NA_real_)
  rk <- rank(c(pos, neg))
  n1 <- length(pos)
  n0 <- length(neg)
  (sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

delong_paired_test <- function(y_true, s1, s2) {
  # Tests H0: AUC(s1) == AUC(s2) using exact DeLong structural components
  idx1 <- which(y_true == 1)
  idx0 <- which(y_true == 0)
  m <- length(idx1)
  n <- length(idx0)
  if (m < 2L || n < 2L) return(list(delta = NA_real_, z = NA_real_, pvalue = NA_real_, ci_low = NA_real_, ci_high = NA_real_))

  calc_v <- function(s) {
    x <- s[idx1]
    y0 <- s[idx0]
    psi <- outer(x, y0, function(a, b) ifelse(a > b, 1.0, ifelse(a == b, 0.5, 0.0)))
    v10 <- rowMeans(psi)
    v01 <- colMeans(psi)
    list(auc = mean(v10), v10 = v10, v01 = v01)
  }
  c1 <- calc_v(s1)
  c2 <- calc_v(s2)
  S10 <- stats::cov(cbind(c1$v10, c2$v10))
  S01 <- stats::cov(cbind(c1$v01, c2$v01))
  S <- S10 / m + S01 / n
  L <- c(1, -1)
  var_diff <- as.numeric(t(L) %*% S %*% L)
  delta <- c1$auc - c2$auc
  if (!is.finite(var_diff) || var_diff <= 1e-15) {
    return(list(delta = delta, z = 0.0, pvalue = 1.0, ci_low = delta, ci_high = delta))
  }
  se <- sqrt(var_diff)
  z <- delta / se
  pval <- 2.0 * stats::pnorm(abs(z), lower.tail = FALSE)
  list(delta = delta, z = z, pvalue = pval, ci_low = delta - 1.96 * se, ci_high = delta + 1.96 * se)
}

calc_binary_metrics <- function(y_true, prob) {
  auc <- calc_auc(y_true, prob)
  pred <- as.numeric(prob >= 0.5)
  tp <- sum(pred == 1 & y_true == 1)
  tn <- sum(pred == 0 & y_true == 0)
  fp <- sum(pred == 1 & y_true == 0)
  fn <- sum(pred == 0 & y_true == 1)
  sens <- if ((tp + fn) > 0) tp / (tp + fn) else 0
  spec <- if ((tn + fp) > 0) tn / (tn + fp) else 0
  bal_acc <- 0.5 * (sens + spec)
  f1_pos <- if ((2 * tp + fp + fn) > 0) 2 * tp / (2 * tp + fp + fn) else 0
  f1_neg <- if ((2 * tn + fp + fn) > 0) 2 * tn / (2 * tn + fp + fn) else 0
  macro_f1 <- 0.5 * (f1_pos + f1_neg)
  brier <- mean((prob - y_true)^2)
  c(auc = auc, balanced_acc = bal_acc, macro_f1 = macro_f1, brier = brier)
}

calc_cont_metrics <- function(y_true, pred) {
  rss <- sum((y_true - pred)^2)
  tss <- sum((y_true - mean(y_true))^2)
  r2 <- if (tss > 1e-12) 1 - rss / tss else NA_real_
  rmse <- sqrt(mean((y_true - pred)^2))
  mae <- mean(abs(y_true - pred))
  r_val <- if (stats::sd(pred) > 1e-12) stats::cor(y_true, pred) else 0
  c(r2 = r2, pearson_r = r_val, rmse = rmse, mae = mae)
}

# 4. Run Repeated Stratified K-Fold CV (Single-Omics, Early Fusion, Late Stacking)
set.seed(as.integer(opts$seed))
model_names <- c(mod_names, "Early_Fusion", "Late_Fusion")
n_rep <- as.integer(opts$repeats)

# Store per-repeat OOF predictions: list[model] -> matrix(n_samp x n_rep)
oof_store <- lapply(model_names, function(x) matrix(NA_real_, nrow = n_samp, ncol = n_rep))
names(oof_store) <- model_names
meta_weight_accum <- matrix(0, nrow = 0L, ncol = length(mod_names))
colnames(meta_weight_accum) <- mod_names

make_folds <- function(y_vec, k, is_bin) {
  n <- length(y_vec)
  f <- integer(n)
  if (is_bin) {
    i1 <- sample(which(y_vec == 1))
    i0 <- sample(which(y_vec == 0))
    f[i1] <- rep(seq_len(k), length.out = length(i1))
    f[i0] <- rep(seq_len(k), length.out = length(i0))
  } else {
    ord <- order(y_vec)
    # Stratified quantile binning for continuous outcomes
    bins <- rep(seq_len(k), length.out = n)
    for (b in seq_len(ceiling(n / k))) {
      s_idx <- ((b - 1L) * k + 1L):min(b * k, n)
      f[ord[s_idx]] <- sample(seq_len(length(s_idx)))
    }
  }
  f
}

for (rep_i in seq_len(n_rep)) {
  fold_id <- make_folds(y, folds_eff, task == "binary")
  for (fk in seq_len(folds_eff)) {
    tr_idx <- which(fold_id != fk)
    te_idx <- which(fold_id == fk)
    y_tr <- y[tr_idx]

    # Preprocess each modality strictly on tr_idx
    blk_tr <- list()
    blk_te <- list()
    base_te_preds <- matrix(NA_real_, nrow = length(te_idx), ncol = length(mod_names))
    colnames(base_te_preds) <- mod_names

    # Inner-CV base predictions on tr_idx for leak-free Late Stacking
    inner_k <- if (task == "binary") min(3L, sum(y_tr == 1), sum(y_tr == 0)) else min(3L, floor(length(y_tr) / 2L))
    inner_k <- max(2L, inner_k)
    inner_f <- make_folds(y_tr, inner_k, task == "binary")
    base_tr_oof <- matrix(NA_real_, nrow = length(tr_idx), ncol = length(mod_names))
    colnames(base_tr_oof) <- mod_names

    for (mi in seq_along(mod_names)) {
      nm <- mod_names[mi]
      prp <- prep_block_fold(X_list[[nm]][tr_idx, , drop = FALSE], X_list[[nm]][te_idx, , drop = FALSE], opts$max_features)
      blk_tr[[nm]] <- prp$tr
      blk_te[[nm]] <- prp$te

      if (task == "binary") {
        fit_b <- fit_predict_ridge_bin(prp$tr, y_tr, prp$te, lambda_grid, inner_f = inner_f)
        p_te <- fit_b$pred
        base_tr_oof[, mi] <- fit_b$tr_oof
      } else {
        p_te <- fit_predict_ridge_cont(prp$tr, y_tr, prp$te, lambda_grid)
        for (ik in seq_len(inner_k)) {
          itr <- which(inner_f != ik)
          iva <- which(inner_f == ik)
          base_tr_oof[iva, mi] <- fit_predict_ridge_cont(prp$tr[itr, , drop = FALSE], y_tr[itr], prp$tr[iva, , drop = FALSE], lambda_grid)
        }
      }
      oof_store[[nm]][te_idx, rep_i] <- p_te
      base_te_preds[, mi] <- p_te
    }

    # Early Fusion: block-normalized concatenation
    X_early_tr <- do.call(cbind, blk_tr)
    X_early_te <- do.call(cbind, blk_te)
    if (task == "binary") {
      oof_store[["Early_Fusion"]][te_idx, rep_i] <- fit_predict_ridge_bin(X_early_tr, y_tr, X_early_te, lambda_grid, inner_f = inner_f)$pred
    } else {
      oof_store[["Early_Fusion"]][te_idx, rep_i] <- fit_predict_ridge_cont(X_early_tr, y_tr, X_early_te, lambda_grid)
    }

    # Late Fusion: calibrated ridge stacking on inner-CV base predictions
    if (task == "binary") {
      logit <- function(p) { pc <- pmin(pmax(p, 1e-4), 1 - 1e-4); log(pc / (1 - pc)) }
      Z_meta_tr <- logit(base_tr_oof)
      Z_meta_te <- logit(base_te_preds)
      meta_fit <- fit_predict_ridge_bin(Z_meta_tr, y_tr, Z_meta_te, c(0.1, 1.0, 10.0), inner_f = inner_f)
      oof_store[["Late_Fusion"]][te_idx, rep_i] <- meta_fit$pred
      if (length(meta_fit$coef) == length(mod_names)) meta_weight_accum <- rbind(meta_weight_accum, meta_fit$coef)
    } else {
      oof_store[["Late_Fusion"]][te_idx, rep_i] <- fit_predict_ridge_cont(base_tr_oof, y_tr, base_te_preds, c(0.1, 1.0, 10.0))
      sv_m <- svd(scale(base_tr_oof, center = TRUE, scale = FALSE))
      kd <- sv_m$d > 1e-10
      if (any(kd)) {
        w_m <- as.numeric(sv_m$v[, kd, drop = FALSE] %*% ((sv_m$d[kd] / (sv_m$d[kd]^2 + 1.0)) * crossprod(sv_m$u[, kd, drop = FALSE], y_tr - mean(y_tr))))
        if (length(w_m) == length(mod_names)) meta_weight_accum <- rbind(meta_weight_accum, w_m)
      }
    }
  }
}

# 5. Aggregate benchmark metrics & paired incremental value tests
bench_rows <- list()
avg_oof <- list()
for (mn in model_names) {
  mat_p <- oof_store[[mn]]
  avg_p <- rowMeans(mat_p, na.rm = TRUE)
  avg_oof[[mn]] <- avg_p
  m_type <- if (mn %in% mod_names) "Single_Omics" else "Multi_Omics_Fusion"
  if (task == "binary") {
    rep_m <- t(vapply(seq_len(n_rep), function(r) calc_binary_metrics(y, mat_p[, r]), numeric(4L)))
    pool_m <- calc_binary_metrics(y, avg_p)
    bench_rows[[mn]] <- data.frame(
      model = mn,
      model_type = m_type,
      primary_metric = "ROC_AUC",
      mean_score = round(mean(rep_m[, "auc"], na.rm = TRUE), 4),
      sd_score = round(stats::sd(rep_m[, "auc"], na.rm = TRUE), 4),
      pooled_oof_score = round(pool_m["auc"], 4),
      balanced_acc = round(mean(rep_m[, "balanced_acc"], na.rm = TRUE), 4),
      macro_f1 = round(mean(rep_m[, "macro_f1"], na.rm = TRUE), 4),
      brier_score = round(mean(rep_m[, "brier"], na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  } else {
    rep_m <- t(vapply(seq_len(n_rep), function(r) calc_cont_metrics(y, mat_p[, r]), numeric(4L)))
    pool_m <- calc_cont_metrics(y, avg_p)
    bench_rows[[mn]] <- data.frame(
      model = mn,
      model_type = m_type,
      primary_metric = "R_squared",
      mean_score = round(mean(rep_m[, "r2"], na.rm = TRUE), 4),
      sd_score = round(stats::sd(rep_m[, "r2"], na.rm = TRUE), 4),
      pooled_oof_score = round(pool_m["r2"], 4),
      pearson_r = round(mean(rep_m[, "pearson_r"], na.rm = TRUE), 4),
      rmse = round(mean(rep_m[, "rmse"], na.rm = TRUE), 4),
      mae = round(mean(rep_m[, "mae"], na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  }
}
bench_df <- do.call(rbind, bench_rows)
rownames(bench_df) <- NULL

# Best single-omics comparator
single_df <- bench_df[bench_df$model_type == "Single_Omics", , drop = FALSE]
best_single_row <- single_df[which.max(single_df$mean_score), , drop = FALSE]
best_single_name <- best_single_row$model[1L]

delta_rows <- list()
for (fn in c("Early_Fusion", "Late_Fusion")) {
  if (task == "binary") {
    dl <- delong_paired_test(y, avg_oof[[fn]], avg_oof[[best_single_name]])
    delta_rows[[fn]] <- data.frame(
      fusion_model = fn,
      comparator = best_single_name,
      test_method = "Paired_DeLong_ROC",
      metric = "delta_AUC",
      delta_value = round(dl$delta, 4),
      ci_low = round(dl$ci_low, 4),
      ci_high = round(dl$ci_high, 4),
      statistic = round(dl$z, 4),
      pvalue = dl$pvalue,
      significant_gain = is.finite(dl$pvalue) && dl$delta > 0 && dl$pvalue < 0.05,
      stringsAsFactors = FALSE
    )
  } else {
    se_fus <- (y - avg_oof[[fn]])^2
    se_sgl <- (y - avg_oof[[best_single_name]])^2
    wt <- stats::wilcox.test(se_sgl, se_fus, paired = TRUE, exact = FALSE)
    tss <- sum((y - mean(y))^2)
    d_r2 <- (1 - sum(se_fus) / tss) - (1 - sum(se_sgl) / tss)
    # Bootstrap 95% CI for delta R2
    set.seed(as.integer(opts$seed) + 101L)
    b_vals <- replicate(500L, {
      bi <- sample.int(n_samp, n_samp, replace = TRUE)
      tb <- sum((y[bi] - mean(y[bi]))^2)
      if (tb <= 1e-12) return(NA_real_)
      (1 - sum(se_fus[bi]) / tb) - (1 - sum(se_sgl[bi]) / tb)
    })
    b_vals <- b_vals[is.finite(b_vals)]
    ci <- if (length(b_vals) > 10L) stats::quantile(b_vals, c(0.025, 0.975)) else c(NA_real_, NA_real_)
    delta_rows[[fn]] <- data.frame(
      fusion_model = fn,
      comparator = best_single_name,
      test_method = "Paired_Wilcoxon_SE_Bootstrap_dR2",
      metric = "delta_R2",
      delta_value = round(d_r2, 4),
      ci_low = round(ci[1L], 4),
      ci_high = round(ci[2L], 4),
      statistic = as.numeric(wt$statistic),
      pvalue = as.numeric(wt$p.value),
      significant_gain = is.finite(wt$p.value) && d_r2 > 0 && wt$p.value < 0.05,
      stringsAsFactors = FALSE
    )
  }
}
delta_df <- do.call(rbind, delta_rows)
rownames(delta_df) <- NULL

# OOF table
oof_df <- data.frame(sample = shared, outcome_obs = y, stringsAsFactors = FALSE)
for (mn in model_names) oof_df[[paste0("pred_", mn)]] <- round(avg_oof[[mn]], 5)

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
bench_path <- file.path(opts$output_dir, "fusion_benchmark.tsv")
delta_path <- file.path(opts$output_dir, "fusion_delta_tests.tsv")
oof_path <- file.path(opts$output_dir, "oof_predictions.tsv")
fig_path <- file.path(opts$output_dir, "mo_fusion_eval.png")

data.table::fwrite(bench_df, bench_path, sep = "\t")
data.table::fwrite(delta_df, delta_path, sep = "\t")
data.table::fwrite(oof_df, oof_path, sep = "\t")

params_meta <- list(
  modalities = mod_names,
  task = task,
  outcome_col = opts$outcome_col,
  folds = folds_eff,
  repeats = n_rep,
  max_features = opts$max_features
)
write_artifact(bench_path, tool = "mo_fusion_eval", title = "Multi-Omics Fusion Benchmark Summary",
               inputs = c(unname(unlist(mat_paths)), opts$metadata), parameters = params_meta, shape = dim(bench_df))
write_artifact(delta_path, tool = "mo_fusion_eval", title = "Fusion vs Best Single-Omics Incremental Value Tests",
               inputs = c(unname(unlist(mat_paths)), opts$metadata), parameters = params_meta, shape = dim(delta_df))
write_artifact(oof_path, tool = "mo_fusion_eval", title = "Out-of-Fold Cross-Validation Predictions",
               inputs = c(unname(unlist(mat_paths)), opts$metadata), parameters = params_meta, shape = dim(oof_df))

# 6. Publication-grade 2-panel figure
bench_plot <- bench_df
bench_plot$model <- factor(bench_plot$model, levels = bench_plot$model)
bench_plot$ymin <- bench_plot$mean_score - ifelse(is.finite(bench_plot$sd_score), bench_plot$sd_score, 0)
bench_plot$ymax <- bench_plot$mean_score + ifelse(is.finite(bench_plot$sd_score), bench_plot$sd_score, 0)

p1 <- ggplot(bench_plot, aes(x = model, y = mean_score, fill = model_type)) +
  geom_col(width = 0.62, color = "#0F172A", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.18, linewidth = 0.6, color = "#0F172A") +
  geom_hline(yintercept = best_single_row$mean_score[1L], linetype = "dashed", color = "#C0392B", linewidth = 0.6) +
  scale_fill_manual(values = c("Single_Omics" = "#5D6D7E", "Multi_Omics_Fusion" = "#1B4F72"), name = "Model") +
  labs(
    title = "A. Single-Omics vs Fusion CV Performance",
    subtitle = sprintf("%dx%d-fold CV (n=%d); dashed = best single (%s)", n_rep, folds_eff, n_samp, best_single_name),
    x = NULL,
    y = if (task == "binary") "Out-of-Fold ROC-AUC (Mean +/- SD)" else "Out-of-Fold R^2 (Mean +/- SD)"
  ) +
  theme_phi(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

if (task == "binary") {
  build_roc <- function(y_t, sc, label) {
    ord <- order(sc, decreasing = TRUE)
    yt <- y_t[ord]
    tpr <- c(0, cumsum(yt == 1) / sum(yt == 1))
    fpr <- c(0, cumsum(yt == 0) / sum(yt == 0))
    data.frame(fpr = fpr, tpr = tpr, model = label, stringsAsFactors = FALSE)
  }
  show_models <- unique(c(best_single_name, "Early_Fusion", "Late_Fusion"))
  roc_df <- do.call(rbind, lapply(show_models, function(mn) {
    auc_v <- bench_df$pooled_oof_score[bench_df$model == mn][1L]
    build_roc(y, avg_oof[[mn]], sprintf("%s (AUC=%.3f)", mn, auc_v))
  }))
  p2 <- ggplot(roc_df, aes(x = fpr, y = tpr, color = model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94A3B8") +
    geom_path(linewidth = 1.1) +
    scale_color_manual(values = PHI_PALETTE[seq_len(length(show_models))], name = NULL) +
    labs(
      title = "B. Out-of-Fold ROC Curves",
      subtitle = sprintf("Early vs %s: dAUC=%+.3f (p=%.3g)", best_single_name, delta_df$delta_value[1L], delta_df$pvalue[1L]),
      x = "False Positive Rate (1 - Specificity)",
      y = "True Positive Rate (Sensitivity)"
    ) +
    theme_phi(base_size = 10) +
    theme(legend.position = "bottom")
} else {
  best_fus <- if (bench_df$pooled_oof_score[bench_df$model == "Early_Fusion"] >= bench_df$pooled_oof_score[bench_df$model == "Late_Fusion"]) "Early_Fusion" else "Late_Fusion"
  sc_df <- data.frame(obs = y, pred = avg_oof[[best_fus]])
  p2 <- ggplot(sc_df, aes(x = obs, y = pred)) +
    geom_point(color = "#1B4F72", alpha = 0.8, size = 2.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#C0392B") +
    labs(
      title = paste0("B. Observed vs OOF Predicted (", best_fus, ")"),
      subtitle = sprintf("R^2 = %.3f vs %s = %.3f", bench_df$pooled_oof_score[bench_df$model == best_fus], best_single_name, best_single_row$pooled_oof_score[1L]),
      x = paste0("Observed ", opts$outcome_col),
      y = "Out-of-Fold Predicted"
    ) +
    theme_phi(base_size = 10)
}

if (requireNamespace("patchwork", quietly = TRUE)) {
  combined <- patchwork::wrap_plots(p1, p2, ncol = 2L)
} else {
  combined <- p1
}
invisible(save_png(combined, fig_path, width = 11.6, height = 5.2, dpi = 300))
invisible(write_artifact(fig_path, tool = "mo_fusion_eval", title = "Multi-Omics Fusion Benchmark & ROC/Calibration Plot",
               inputs = c(unname(unlist(mat_paths)), opts$metadata), parameters = params_meta))

best_fusion_idx <- which.max(bench_df$mean_score[bench_df$model_type == "Multi_Omics_Fusion"])
best_fusion_row <- bench_df[bench_df$model_type == "Multi_Omics_Fusion", , drop = FALSE][best_fusion_idx, , drop = FALSE]

late_weights <- if (nrow(meta_weight_accum) > 0L) as.list(round(colMeans(meta_weight_accum, na.rm = TRUE), 4)) else NULL

emit(list(
  status = "ok",
  tool = "mo_fusion_eval",
  late_fusion_weights = late_weights,
  task = task,
  n_samples = n_samp,
  modalities = mod_names,
  folds = folds_eff,
  repeats = n_rep,
  best_single_omics = best_single_name,
  best_single_score = best_single_row$mean_score[1L],
  best_fusion_model = best_fusion_row$model[1L],
  best_fusion_score = best_fusion_row$mean_score[1L],
  benchmark = bench_df,
  delta_tests = delta_df,
  outputs = list(
    fusion_benchmark = bench_path,
    fusion_delta_tests = delta_path,
    oof_predictions = oof_path,
    figure = fig_path
  )
))
