#!/usr/bin/env Rscript
# Fixed-order LC-MS signal preprocessing: Impute -> Normalize -> Transform.

suppressPackageStartupMessages({
  library(ggplot2)
})

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Input feature intensity table TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV (for QC-reference PQN and diagnostic plots)"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Group column in metadata (default group)"),
  list(flag = "--impute", dest = "impute", type = "character", default = "half_min",
       help = "Missing-value imputation (NA and <=0 treated as missing): half_min (default), min, knn, qrilc, zero, none"),
  list(flag = "--knn_k", dest = "knn_k", type = "integer", default = 5L,
       help = "Number of neighbors k for --impute knn (default 5)"),
  list(flag = "--normalize", dest = "normalize", type = "character", default = "pqn",
       help = "Sample normalization: pqn (default), tic, median, is, none"),
  list(flag = "--is_feature", dest = "is_feature", type = "character", default = NULL,
       help = "Internal standard feature_id required when --normalize is"),
  list(flag = "--transform", dest = "transform", type = "character", default = "log2",
       help = "Variance-stabilizing transform: log2 (default), log10, glog, none"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L,
       help = "Random seed for QRILC / kNN reproducibility (default 42)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for preprocessed matrix and QC boxplot")
), description = "Preprocess LC-MS feature matrix in fixed order: impute -> normalize -> transform")

ft <- read_feature_table(opts$input)
mat_raw <- ft$intensity_mat
mat <- mat_raw
storage.mode(mat) <- "double"

# Treat NA, non-finite, and <= 0 as missing before imputation
missing_mask <- !is.finite(mat) | (mat <= 0)
n_missing_before <- sum(missing_mask)
mat[missing_mask] <- NA_real_

imp_method <- tolower(opts$impute)
norm_method <- tolower(opts$normalize)
trans_method <- tolower(opts$transform)

if (!(imp_method %in% c("none", "half_min", "min", "zero", "knn", "qrilc"))) {
  fail(sprintf("Unsupported --impute method '%s'", opts$impute))
}
if (!(norm_method %in% c("none", "pqn", "tic", "median", "is"))) {
  fail(sprintf("Unsupported --normalize method '%s'", opts$normalize))
}
if (!(trans_method %in% c("none", "log2", "log10", "glog"))) {
  fail(sprintf("Unsupported --transform method '%s'", opts$transform))
}

# 1. Imputation
set.seed(as.integer(opts$seed))
global_pos <- mat[is.finite(mat) & mat > 0]
global_min <- if (length(global_pos) > 0L) min(global_pos) else 1.0

if (imp_method == "half_min" || imp_method == "min") {
  mult <- if (imp_method == "half_min") 0.5 else 1.0
  for (i in seq_len(nrow(mat))) {
    na_i <- is.na(mat[i, ])
    if (!any(na_i)) next
    obs <- mat[i, !na_i]
    fill_v <- if (length(obs) > 0L) min(obs) * mult else global_min * mult
    mat[i, na_i] <- fill_v
  }
} else if (imp_method == "zero") {
  mat[is.na(mat)] <- 0.0
} else if (imp_method == "qrilc") {
  # Left-censored log-normal quantile draw (MinProb / QRILC-style for MNAR LC-MS missingness)
  for (i in seq_len(nrow(mat))) {
    na_i <- is.na(mat[i, ])
    if (!any(na_i)) next
    obs <- log2(mat[i, !na_i])
    if (length(obs) >= 3L) {
      mu <- mean(obs)
      sd_v <- stats::sd(obs)
      if (!is.finite(sd_v) || sd_v <= 0) sd_v <- 0.25
      q_low <- as.numeric(stats::quantile(obs, probs = 0.01, names = FALSE))
      draws <- stats::rnorm(sum(na_i), mean = q_low, sd = max(0.05, 0.3 * sd_v))
      mat[i, na_i] <- 2^draws
    } else {
      fill_v <- if (length(obs) > 0L) min(2^obs) * 0.5 else global_min * 0.5
      mat[i, na_i] <- fill_v
    }
  }
} else if (imp_method == "knn") {
  if (any(is.na(mat))) {
    if (requireNamespace("impute", quietly = TRUE) && nrow(mat) >= 3L && ncol(mat) >= 3L) {
      k_eff <- max(1L, min(as.integer(opts$knn_k), nrow(mat) - 1L, ncol(mat) - 1L))
      mat <- tryCatch(
        impute::impute.knn(mat, k = k_eff, rng.seed = as.integer(opts$seed))$data,
        error = function(e) mat
      )
    }
    # Pure-R fallback if impute.knn unavailable or left NAs
    if (any(is.na(mat))) {
      for (i in seq_len(nrow(mat))) {
        na_i <- is.na(mat[i, ])
        if (!any(na_i)) next
        obs <- mat[i, !na_i]
        mat[i, na_i] <- if (length(obs) > 0L) stats::median(obs) else global_min * 0.5
      }
    }
  }
}

n_imputed <- n_missing_before - sum(is.na(mat))

# 2. Normalization
norm_factors <- rep(1.0, ncol(mat))
names(norm_factors) <- colnames(mat)

if (norm_method == "tic") {
  cs <- colSums(mat, na.rm = TRUE)
  cs[cs <= 0] <- 1.0
  norm_factors <- cs / stats::median(cs)
  mat <- sweep(mat, 2L, norm_factors, "/")
} else if (norm_method == "median") {
  cm <- apply(mat, 2L, stats::median, na.rm = TRUE)
  cm[!is.finite(cm) | cm <= 0] <- 1.0
  norm_factors <- cm / stats::median(cm)
  mat <- sweep(mat, 2L, norm_factors, "/")
} else if (norm_method == "pqn") {
  # Probabilistic Quotient Normalization (Dieterle et al. 2006)
  # First normalize each sample to median TIC, then compute median reference spectrum
  cs <- colSums(mat, na.rm = TRUE)
  cs[cs <= 0] <- 1.0
  m_tic <- sweep(mat, 2L, cs / stats::median(cs), "/")
  ref_spec <- apply(m_tic, 1L, stats::median, na.rm = TRUE)
  valid_ref <- is.finite(ref_spec) & ref_spec > 0
  if (!any(valid_ref)) fail("PQN normalization failed: reference spectrum has no positive values.")
  quot <- sweep(m_tic[valid_ref, , drop = FALSE], 1L, ref_spec[valid_ref], "/")
  pqn_fac <- apply(quot, 2L, function(x) {
    v <- x[is.finite(x) & x > 0]
    if (length(v) == 0L) 1.0 else stats::median(v)
  })
  pqn_fac[!is.finite(pqn_fac) | pqn_fac <= 0] <- 1.0
  norm_factors <- (cs / stats::median(cs)) * pqn_fac
  mat <- sweep(m_tic, 2L, pqn_fac, "/")
} else if (norm_method == "is") {
  if (is.null(opts$is_feature) || !nzchar(opts$is_feature)) {
    fail("--normalize is requires --is_feature <feature_id>.")
  }
  idx_is <- match(opts$is_feature, rownames(mat))
  if (is.na(idx_is)) {
    fail(sprintf("Internal standard feature '%s' not found in feature table.", opts$is_feature))
  }
  is_vals <- as.numeric(mat[idx_is, ])
  if (any(!is.finite(is_vals) | is_vals <= 0)) {
    fail(sprintf("Internal standard feature '%s' has missing or non-positive values.", opts$is_feature))
  }
  norm_factors <- is_vals / stats::median(is_vals)
  mat <- sweep(mat, 2L, norm_factors, "/")
}

# 3. Transformation
if (trans_method %in% c("log2", "log10")) {
  if (any(is.na(mat)) || any(mat <= 0, na.rm = TRUE)) {
    fail(
      sprintf("Cannot apply %s transform: matrix contains NA or non-positive values (<=0).", trans_method),
      fix = "Use --impute half_min (or min/knn/qrilc) before log transform, or use --transform glog / none."
    )
  }
  mat <- if (trans_method == "log2") log2(mat) else log10(mat)
} else if (trans_method == "glog") {
  pos <- mat[is.finite(mat) & mat > 0]
  lam <- if (length(pos) > 0L) (stats::quantile(pos, 0.05, names = FALSE))^2 else 1.0
  mat <- log2((mat + sqrt(mat^2 + lam)) / 2.0)
}

value_semantics <- if (trans_method != "none") {
  "log_transformed"
} else if (norm_method != "none") {
  "normalized"
} else {
  "raw_intensity"
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
out_df <- build_feature_output_df(ft$annot_df, mat)
out_path <- file.path(opts$output_dir, "preprocessed_matrix.tsv")
plot_path <- file.path(opts$output_dir, "preprocess_summary.png")
write_tsv_utf8(out_df, out_path)

# Diagnostic boxplot of sample medians/distributions after preprocessing
plot_df <- data.frame(
  sample_id = rep(factor(colnames(mat), levels = colnames(mat)), each = nrow(mat)),
  value = as.numeric(mat),
  stringsAsFactors = FALSE
)
plot_df <- plot_df[is.finite(plot_df$value), , drop = FALSE]
# Downsample if very large for fast plotting
if (nrow(plot_df) > 100000L) {
  set.seed(42L)
  plot_df <- plot_df[sample.int(nrow(plot_df), 100000L), , drop = FALSE]
}

p <- ggplot(plot_df, aes(x = sample_id, y = value)) +
  geom_boxplot(fill = "#1d6996", alpha = 0.65, outlier.size = 0.5, outlier.alpha = 0.3) +
  labs(
    title = sprintf("Post-Preprocess Sample Distributions (%s -> %s -> %s)", imp_method, norm_method, trans_method),
    x = "Sample",
    y = if (trans_method != "none") paste0(trans_method, " Intensity") else "Normalized Intensity"
  ) +
  theme_phi(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_ggplot(p, plot_path, width = max(7.0, min(14.0, 0.4 * ncol(mat) + 3.0)), height = 5.0)

artifacts <- list(
  preprocessed_matrix = write_artifact(
    out_path, tool = "mb_preprocess", title = "Preprocessed LC-MS feature matrix",
    inputs = opts$input,
    parameters = list(impute = imp_method, normalize = norm_method, transform = trans_method),
    shape = list(rows = nrow(out_df), cols = ncol(out_df)),
    scientific_context = list(valueSemantics = value_semantics, sampleIds = colnames(mat))
  ),
  summary_plot = write_artifact(plot_path, tool = "mb_preprocess", title = "Post-preprocess sample intensity distributions", inputs = opts$input)
)

emit(list(
  tool = "mb_preprocess",
  n_features = as.integer(nrow(mat)),
  n_samples = as.integer(ncol(mat)),
  n_missing_before = as.integer(n_missing_before),
  n_imputed = as.integer(n_imputed),
  impute_method = imp_method,
  normalize_method = norm_method,
  transform_method = trans_method,
  value_semantics = value_semantics,
  is_logged = trans_method != "none",
  artifacts = artifacts
))
