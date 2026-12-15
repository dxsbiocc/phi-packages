#!/usr/bin/env Rscript
# meth_clock.R — Epigenetic Clock & Age Acceleration Analysis.
# Supports:
#   - Horvath 2013 piecewise log-linear age transformation (adult.age = 20)
#   - Linear epigenetic clocks (Hannum 2013, PhenoAge/Levine 2018, SkinBlood, custom)
# Computes DNAmAge, AgeAccelDiff, AgeAccelResid (lm(DNAmAge ~ ChronoAge)),
# Intrinsic Epigenetic Age Acceleration (IEAA when cell-fraction covariates are supplied),
# calibration statistics (r, rho, MAE, MedAE, RMSE), and 2-panel diagnostic figure.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--matrix", dest = "matrix", type = "character", required = TRUE),
  list(flag = "--clock_coeffs", dest = "clock_coeffs", type = "character", required = TRUE),
  list(flag = "--transform", dest = "transform", type = "character", default = "horvath"),
  list(flag = "--adult_age", dest = "adult_age", type = "double", default = 20.0),
  list(flag = "--intercept", dest = "intercept", type = "double", default = NULL),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--age_col", dest = "age_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Epigenetic clock age estimation and age acceleration (EAA / IEAA) analysis")

transform_mode <- tolower(trimws(opts$transform))
if (!(transform_mode %in% c("horvath", "linear"))) {
  fail(paste0("Unsupported --transform '", opts$transform, "'. Choose 'horvath' or 'linear'."))
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load methylation matrix (convert to beta [0, 1])
mm <- read_meth_matrix(opts$matrix)
beta_mat <- if (mm$scale == "m_value") m_to_beta(mm$mat) else mm$mat
beta_mat <- pmin(pmax(beta_mat, 0), 1)

# 2. Load clock coefficients table
cdf <- read_table(opts$clock_coeffs)
lc <- tolower(colnames(cdf))
id_col <- colnames(cdf)[which(lc %in% c("cpg_id", "probe_id", "feature_id", "cpgmarker", "cpg", "id"))[1L]]
w_col <- colnames(cdf)[which(lc %in% c("weight", "coef", "coefficient", "coefficienttraining", "beta"))[1L]]
ref_col <- colnames(cdf)[which(lc %in% c("ref_beta", "mean_beta", "median_beta", "gold_mean", "imputation_value"))[1L]]
if (is.na(id_col)) id_col <- colnames(cdf)[[1L]]
if (is.na(w_col)) {
  if (ncol(cdf) < 2L) fail("Clock coefficients table must have at least 2 columns (cpg_id, weight).")
  w_col <- colnames(cdf)[[2L]]
}

cdf[[id_col]] <- trimws(as.character(cdf[[id_col]]))
cdf[[w_col]] <- suppressWarnings(as.numeric(cdf[[w_col]]))
cdf <- cdf[!is.na(cdf[[id_col]]) & nzchar(cdf[[id_col]]) & is.finite(cdf[[w_col]]), , drop = FALSE]

# Extract intercept row if present
int_mask <- tolower(cdf[[id_col]]) %in% c("(intercept)", "intercept")
intercept_val <- if (!is.null(opts$intercept) && is.finite(opts$intercept)) {
  as.numeric(opts$intercept)
} else if (any(int_mask)) {
  sum(cdf[[w_col]][int_mask])
} else {
  0.0
}
probe_df <- cdf[!int_mask, , drop = FALSE]
probe_df <- probe_df[!duplicated(probe_df[[id_col]]), , drop = FALSE]
n_clock_probes <- nrow(probe_df)
if (n_clock_probes == 0L) fail("No CpG probe weights found in --clock_coeffs.")

# 3. Match probes & impute missing entries
matched_ids <- intersect(probe_df[[id_col]], rownames(beta_mat))
n_matched <- length(matched_ids)
if (n_matched == 0L) {
  fail("Zero overlap between methylation matrix probes and --clock_coeffs CpG IDs.")
}
coverage_frac <- n_matched / n_clock_probes

warnings_out <- character(0)
if (coverage_frac < 0.80) {
  warnings_out <- c(warnings_out, sprintf(
    "Low clock probe coverage: %d/%d (%.1f%%) clock CpGs present; age estimates may be biased.",
    n_matched, n_clock_probes, 100 * coverage_frac))
}

samples <- colnames(beta_mat)
n_samples <- length(samples)
weights_all <- stats::setNames(probe_df[[w_col]], probe_df[[id_col]])

# Build complete beta submatrix for all clock probes
B_clock <- matrix(NA_real_, nrow = n_clock_probes, ncol = n_samples,
                  dimnames = list(probe_df[[id_col]], samples))
B_clock[matched_ids, ] <- beta_mat[matched_ids, , drop = FALSE]

# Track per-sample observed clock probes before imputation
obs_per_sample <- colSums(is.finite(B_clock))

# Impute partial NAs in matched probes with cohort row mean, and missing probes with ref_beta (or 0 contribution)
ref_vals <- if (!is.na(ref_col)) {
  rv <- suppressWarnings(as.numeric(probe_df[[ref_col]]))
  stats::setNames(rv, probe_df[[id_col]])
} else {
  stats::setNames(rep(NA_real_, n_clock_probes), probe_df[[id_col]])
}

row_means <- rowMeans(B_clock, na.rm = TRUE)
n_imputed_ref <- 0L
n_imputed_zero <- 0L
for (pid in probe_df[[id_col]]) {
  na_idx <- !is.finite(B_clock[pid, ])
  if (any(na_idx)) {
    fill_v <- if (is.finite(row_means[[pid]])) {
      row_means[[pid]]
    } else if (is.finite(ref_vals[[pid]])) {
      n_imputed_ref <- n_imputed_ref + 1L
      ref_vals[[pid]]
    } else {
      n_imputed_zero <- n_imputed_zero + 1L
      0.0
    }
    B_clock[pid, na_idx] <- fill_v
  }
}
if (n_imputed_zero > 0L) {
  warnings_out <- c(warnings_out, sprintf(
    "%d missing clock probe(s) had no ref_beta and were imputed as 0.0; supply ref_beta in --clock_coeffs for unbiased imputation.",
    n_imputed_zero))
}

# 4. Compute linear predictor & inverse Horvath transformation
lin_pred <- as.numeric(intercept_val + crossprod(weights_all[rownames(B_clock)], B_clock))

anti_trafo <- function(x, adult_age = 20.0) {
  ifelse(x < 0, (1.0 + adult_age) * exp(x) - 1.0, (1.0 + adult_age) * x + adult_age)
}

dnam_age <- if (transform_mode == "horvath") {
  anti_trafo(lin_pred, adult_age = opts$adult_age)
} else {
  lin_pred
}

age_df <- data.frame(
  sample_id = samples,
  dnam_age = round(dnam_age, 4),
  n_probes_used = as.integer(obs_per_sample),
  probe_coverage = round(obs_per_sample / n_clock_probes, 4),
  stringsAsFactors = FALSE
)

# 5. Optional chronological age calibration, EAA, IEAA & group tests
has_chrono <- FALSE
has_ieaa <- FALSE
has_group <- FALSE
cal_stats <- list(
  pearson_r = NULL, spearman_rho = NULL, mae = NULL, medae = NULL, rmse = NULL,
  slope = NULL, intercept = NULL, group_test = NULL, group_pvalue = NULL, ieaa_group_pvalue = NULL
)

if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
  if (!(scol %in% colnames(meta))) fail(paste0("sample_col '", scol, "' not found in metadata."))
  meta[[scol]] <- trimws(as.character(meta[[scol]]))
  m_idx <- match(age_df$sample_id, meta[[scol]])

  if (!is.null(opts$group_col) && nzchar(opts$group_col)) {
    if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col '", opts$group_col, "' not found in metadata."))
    age_df$group <- trimws(as.character(meta[[opts$group_col]][m_idx]))
    has_group <- length(unique(age_df$group[!is.na(age_df$group) & nzchar(age_df$group)])) >= 2L
  }

  if (!is.null(opts$age_col) && nzchar(opts$age_col)) {
    if (!(opts$age_col %in% colnames(meta))) fail(paste0("age_col '", opts$age_col, "' not found in metadata."))
    age_df$chrono_age <- suppressWarnings(as.numeric(meta[[opts$age_col]][m_idx]))
    ok_a <- is.finite(age_df$chrono_age) & is.finite(age_df$dnam_age)
    if (sum(ok_a) >= 3L) {
      has_chrono <- TRUE
      age_df$age_accel_diff <- round(age_df$dnam_age - age_df$chrono_age, 4)
      age_sd_ok <- stats::sd(age_df$chrono_age[ok_a]) > 0
      dnam_sd_ok <- stats::sd(age_df$dnam_age[ok_a]) > 0
      eaa_res <- rep(NA_real_, nrow(age_df))
      if (age_sd_ok) {
        fit_eaa <- stats::lm(dnam_age ~ chrono_age, data = age_df[ok_a, , drop = FALSE])
        eaa_res[ok_a] <- stats::residuals(fit_eaa)
        cal_stats$intercept <- round(unname(stats::coef(fit_eaa)[[1L]]), 4)
        cal_stats$slope <- round(unname(stats::coef(fit_eaa)[[2L]]), 4)
      } else {
        eaa_res[ok_a] <- age_df$dnam_age[ok_a] - mean(age_df$dnam_age[ok_a])
        warnings_out <- c(warnings_out, "Chronological age has zero variance; Pearson r/slope omitted and AgeAccelResid centered at cohort mean.")
      }
      age_df$age_accel_resid <- round(eaa_res, 4)

      diffs <- age_df$dnam_age[ok_a] - age_df$chrono_age[ok_a]
      if (age_sd_ok && dnam_sd_ok) {
        cal_stats$pearson_r <- round(stats::cor(age_df$chrono_age[ok_a], age_df$dnam_age[ok_a], method = "pearson"), 4)
        cal_stats$spearman_rho <- round(stats::cor(age_df$chrono_age[ok_a], age_df$dnam_age[ok_a], method = "spearman"), 4)
      }
      cal_stats$mae <- round(mean(abs(diffs)), 3)
      cal_stats$medae <- round(stats::median(abs(diffs)), 3)
      cal_stats$rmse <- round(sqrt(mean(diffs^2)), 3)

      # Intrinsic Epigenetic Age Acceleration (IEAA) adjusting for covariates (e.g. cell fractions)
      if (length(opts$covariates) > 0L) {
        miss_c <- setdiff(opts$covariates, colnames(meta))
        if (length(miss_c) > 0L) fail(paste0("Covariates not found in metadata: ", paste(miss_c, collapse = ", ")))
        cand_safe <- make.names(opts$covariates, unique = TRUE)
        ieaa_df <- data.frame(dnam_age = age_df$dnam_age, chrono_age = age_df$chrono_age)
        for (i in seq_along(opts$covariates)) {
          v <- meta[[opts$covariates[[i]]]][m_idx]
          nv <- suppressWarnings(as.numeric(v))
          ieaa_df[[cand_safe[[i]]]] <- if (sum(!is.na(nv)) >= 0.85 * nrow(ieaa_df) && length(unique(nv[!is.na(nv)])) > 3L) {
            nv
          } else {
            as.factor(trimws(as.character(v)))
          }
        }
        ok_i <- stats::complete.cases(ieaa_df)
        cov_valid <- character(0)
        if (sum(ok_i) >= 4L) {
          for (i in seq_along(cand_safe)) {
            v <- ieaa_df[[cand_safe[[i]]]][ok_i]
            n_uniq <- if (is.factor(v)) length(unique(as.character(v))) else length(unique(v[is.finite(v)]))
            if (n_uniq < 2L) {
              warnings_out <- c(warnings_out, sprintf("Dropped constant IEAA covariate '%s' (only %d unique value).", opts$covariates[[i]], n_uniq))
            } else {
              if (is.factor(v)) ieaa_df[[cand_safe[[i]]]] <- droplevels(ieaa_df[[cand_safe[[i]]]])
              cov_valid <- c(cov_valid, cand_safe[[i]])
            }
          }
        }
        if (length(cov_valid) > 0L && sum(ok_i) > length(cov_valid) + 2L) {
          rhs_terms <- if (age_sd_ok) c("chrono_age", cov_valid) else cov_valid
          fml_i <- stats::as.formula(paste0("dnam_age ~ ", paste(rhs_terms, collapse = " + ")))
          fit_i <- stats::lm(fml_i, data = ieaa_df[ok_i, , drop = FALSE])
          ieaa_res <- rep(NA_real_, nrow(age_df))
          ieaa_res[ok_i] <- stats::residuals(fit_i)
          age_df$ieaa <- round(ieaa_res, 4)
          has_ieaa <- TRUE
        }
      }

      # Group comparison on AgeAccelResid (and IEAA if available)
      if (has_group) {
        ok_g <- ok_a & !is.na(age_df$group) & nzchar(age_df$group)
        grps <- factor(age_df$group[ok_g])
        if (length(levels(grps)) == 2L) {
          cal_stats$group_test <- "Wilcoxon"
          cal_stats$group_pvalue <- signif(suppressWarnings(stats::wilcox.test(age_df$age_accel_resid[ok_g] ~ grps)$p.value), 4)
          if (has_ieaa) {
            ok_gi <- ok_g & is.finite(age_df$ieaa)
            if (length(unique(age_df$group[ok_gi])) == 2L) {
              cal_stats$ieaa_group_pvalue <- signif(suppressWarnings(stats::wilcox.test(age_df$ieaa[ok_gi] ~ factor(age_df$group[ok_gi]))$p.value), 4)
            }
          }
        } else if (length(levels(grps)) > 2L) {
          cal_stats$group_test <- "Kruskal-Wallis"
          cal_stats$group_pvalue <- signif(suppressWarnings(stats::kruskal.test(age_df$age_accel_resid[ok_g] ~ grps)$p.value), 4)
          if (has_ieaa) {
            ok_gi <- ok_g & is.finite(age_df$ieaa)
            if (length(unique(age_df$group[ok_gi])) > 2L) {
              cal_stats$ieaa_group_pvalue <- signif(suppressWarnings(stats::kruskal.test(age_df$ieaa[ok_gi] ~ factor(age_df$group[ok_gi]))$p.value), 4)
            }
          }
        }
      }
    }
  }
}

age_tsv <- file.path(opts$output_dir, "epigenetic_age.tsv")
write_tsv(age_df, age_tsv)

summary_df <- data.frame(
  transform = transform_mode,
  n_samples = n_samples,
  n_clock_probes = n_clock_probes,
  n_matched_probes = n_matched,
  coverage_frac = round(coverage_frac, 4),
  pearson_r = if (is.null(cal_stats$pearson_r)) NA_real_ else cal_stats$pearson_r,
  spearman_rho = if (is.null(cal_stats$spearman_rho)) NA_real_ else cal_stats$spearman_rho,
  mae = if (is.null(cal_stats$mae)) NA_real_ else cal_stats$mae,
  medae = if (is.null(cal_stats$medae)) NA_real_ else cal_stats$medae,
  rmse = if (is.null(cal_stats$rmse)) NA_real_ else cal_stats$rmse,
  group_test = if (is.null(cal_stats$group_test)) NA_character_ else cal_stats$group_test,
  group_pvalue = if (is.null(cal_stats$group_pvalue)) NA_real_ else cal_stats$group_pvalue,
  ieaa_group_pvalue = if (is.null(cal_stats$ieaa_group_pvalue)) NA_real_ else cal_stats$ieaa_group_pvalue,
  stringsAsFactors = FALSE
)
summary_tsv <- file.path(opts$output_dir, "clock_summary.tsv")
write_tsv(summary_df, summary_tsv)

# 6. Publication-grade 2-panel diagnostic figure
if (has_chrono) {
  plot_df <- age_df[is.finite(age_df$chrono_age) & is.finite(age_df$dnam_age), , drop = FALSE]
  can_smooth <- stats::sd(plot_df$chrono_age) > 0
  r_str <- if (is.null(cal_stats$pearson_r) || is.na(cal_stats$pearson_r)) "NA" else sprintf("%.3f", cal_stats$pearson_r)
  if (has_group) {
    plot_df_g <- plot_df[!is.na(plot_df$group) & nzchar(plot_df$group), , drop = FALSE]
    p1 <- ggplot2::ggplot(plot_df_g, ggplot2::aes(x = chrono_age, y = dnam_age, color = group)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#64748b") +
      ggplot2::geom_point(size = 2.4, alpha = 0.85) +
      ggplot2::scale_color_manual(values = phi_palette(length(unique(plot_df_g$group))))
    if (can_smooth) {
      p1 <- p1 + ggplot2::geom_smooth(ggplot2::aes(group = 1), method = "lm", se = TRUE, color = "#1e293b", linewidth = 0.7)
    }
  } else {
    p1 <- ggplot2::ggplot(plot_df, ggplot2::aes(x = chrono_age, y = dnam_age)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#64748b") +
      ggplot2::geom_point(size = 2.4, alpha = 0.85, color = "#1d6996")
    if (can_smooth) {
      p1 <- p1 + ggplot2::geom_smooth(method = "lm", se = TRUE, color = "#cc503e", linewidth = 0.75)
    }
  }
  p1 <- p1 +
    ggplot2::labs(
      title = paste0("Epigenetic Age Calibration (", transform_mode, ")"),
      subtitle = sprintf("r = %s | MAE = %.2f yr | MedAE = %.2f yr | Coverage = %.1f%%",
                         r_str, cal_stats$mae, cal_stats$medae, 100 * coverage_frac),
      x = "Chronological Age (years)", y = "Predicted DNAmAge (years)", color = opts$group_col
    ) +
    theme_phi(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  if (has_group) {
    plot_df_g <- plot_df[!is.na(plot_df$group) & nzchar(plot_df$group), , drop = FALSE]
    p2 <- ggplot2::ggplot(plot_df_g, ggplot2::aes(x = group, y = age_accel_resid, fill = group)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#64748b") +
      ggplot2::geom_boxplot(alpha = 0.75, width = 0.5, outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.14, size = 2.0, alpha = 0.85) +
      ggplot2::scale_fill_manual(values = phi_palette(length(unique(plot_df_g$group))), guide = "none") +
      ggplot2::labs(
        title = "Epigenetic Age Acceleration (EAA)",
        subtitle = sprintf("%s P = %s", cal_stats$group_test, format(cal_stats$group_pvalue, digits = 3)),
        x = opts$group_col, y = "AgeAccelResid (years)"
      ) +
      theme_phi(base_size = 10)
  } else {
    p2 <- ggplot2::ggplot(plot_df, ggplot2::aes(x = chrono_age, y = age_accel_resid)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#cc503e") +
      ggplot2::geom_point(size = 2.3, alpha = 0.85, color = "#0f8554") +
      ggplot2::labs(
        title = "Age Acceleration Residuals",
        x = "Chronological Age (years)", y = "AgeAccelResid (years)"
      ) +
      theme_phi(base_size = 10)
  }
  combined <- p1 + p2 + patchwork::plot_layout(widths = c(1.15, 1.0))
} else {
  p1 <- ggplot2::ggplot(age_df, ggplot2::aes(x = dnam_age)) +
    ggplot2::geom_histogram(bins = min(25L, max(6L, nrow(age_df) %/% 2L)), fill = "#1d6996", color = "white", alpha = 0.85) +
    ggplot2::labs(
      title = paste0("Predicted DNAmAge Distribution (", transform_mode, ")"),
      subtitle = sprintf("n = %d | Median = %.2f yr | Coverage = %.1f%%",
                         n_samples, stats::median(age_df$dnam_age, na.rm = TRUE), 100 * coverage_frac),
      x = "Predicted DNAmAge (years)", y = "Sample Count"
    ) +
    theme_phi(base_size = 10)
  combined <- p1
}

fig_path <- file.path(opts$output_dir, "meth_clock.png")
save_ggplot(combined, fig_path, width = if (has_chrono) 11.2 else 6.8, height = 5.0)

art1 <- write_artifact(age_tsv, "meth_clock", "Per-Sample Epigenetic Age & Acceleration", inputs = c(opts$matrix, opts$clock_coeffs))
art2 <- write_artifact(summary_tsv, "meth_clock", "Epigenetic Clock Calibration Summary", inputs = c(opts$matrix, opts$clock_coeffs))

emit(list(
  status = "ok",
  tool = "meth_clock",
  transform = transform_mode,
  n_samples = n_samples,
  n_clock_probes = n_clock_probes,
  n_matched_probes = n_matched,
  n_imputed_ref = n_imputed_ref,
  n_imputed_zero = n_imputed_zero,
  coverage_frac = round(coverage_frac, 4),
  median_dnam_age = round(stats::median(age_df$dnam_age, na.rm = TRUE), 3),
  calibration = cal_stats,
  has_ieaa = has_ieaa,
  epigenetic_age_tsv = normalizePath(age_tsv, mustWork = FALSE),
  summary_tsv = normalizePath(summary_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2),
  warnings = as.list(warnings_out)
))
