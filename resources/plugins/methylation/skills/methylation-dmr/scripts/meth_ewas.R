#!/usr/bin/env Rscript
# meth_ewas.R — Epigenome-Wide Association Study (EWAS) for continuous or binary
# traits using limma empirical-Bayes moderated linear regression on logit M-values
# (plus beta-scale effect sizes), genomic inflation factor (lambda_GC), GC-adjusted
# p-values, and 2-panel Manhattan + QQ plot.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("limma")
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--matrix", dest = "matrix", type = "character", required = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--trait_col", dest = "trait_col", type = "character", required = TRUE),
  list(flag = "--trait_type", dest = "trait_type", type = "character", default = "auto"),
  list(flag = "--case", dest = "case", type = "character", default = NULL),
  list(flag = "--control", dest = "control", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--probe_coords", dest = "probe_coords", type = "character", default = NULL),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05),
  list(flag = "--gc_correct", dest = "gc_correct", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "EWAS on continuous or binary traits via limma empirical-Bayes + lambda_GC & Manhattan/QQ plots")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
mm <- read_meth_matrix(opts$matrix)
beta_mat <- if (mm$scale == "m_value") m_to_beta(mm$mat) else mm$mat
m_mat <- if (mm$scale == "m_value") mm$mat else beta_to_m(mm$mat)

meta <- read_table(opts$metadata)
scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
if (!(scol %in% colnames(meta))) fail(paste0("sample_col '", scol, "' not found in metadata."))
if (!(opts$trait_col %in% colnames(meta))) fail(paste0("trait_col '", opts$trait_col, "' not found in metadata."))

meta[[scol]] <- trimws(as.character(meta[[scol]]))
meta <- meta[meta[[scol]] %in% colnames(m_mat), , drop = FALSE]
meta <- meta[!duplicated(meta[[scol]]), , drop = FALSE]
if (nrow(meta) == 0L) fail("No overlapping sample IDs between methylation matrix and metadata.")

# Determine trait type (continuous vs binary)
raw_trait <- meta[[opts$trait_col]]
trait_type <- tolower(trimws(opts$trait_type))
if (!(trait_type %in% c("auto", "continuous", "binary"))) {
  fail(paste0("Unsupported --trait_type '", opts$trait_type, "'. Use auto, continuous, or binary."))
}

if (trait_type == "auto") {
  num_t <- suppressWarnings(as.numeric(raw_trait))
  n_non_na <- sum(!is.na(raw_trait) & nzchar(trimws(as.character(raw_trait))))
  n_num <- sum(is.finite(num_t))
  uniq_vals <- unique(trimws(as.character(raw_trait[!is.na(raw_trait) & nzchar(trimws(as.character(raw_trait)))])))
  if (!is.null(opts$case) && nzchar(opts$case)) {
    trait_type <- "binary"
  } else if (n_num >= 0.9 * max(1L, n_non_na) && length(unique(num_t[is.finite(num_t)])) > 2L) {
    trait_type <- "continuous"
  } else if (length(uniq_vals) == 2L) {
    trait_type <- "binary"
  } else {
    fail("Could not infer --trait_type automatically (non-numeric with != 2 levels). Specify --trait_type continuous or binary (with --case and --control).")
  }
}

if (trait_type == "continuous") {
  meta$.trait <- suppressWarnings(as.numeric(raw_trait))
  meta <- meta[is.finite(meta$.trait), , drop = FALSE]
  if (nrow(meta) < 5L || stats::sd(meta$.trait) == 0) {
    fail("Continuous EWAS requires >= 5 samples with non-zero trait variance.")
  }
  trait_label <- paste0(opts$trait_col, " (continuous)")
} else {
  t_str <- trimws(as.character(raw_trait))
  lvls_all <- sort(unique(t_str[!is.na(t_str) & nzchar(t_str)]))
  has_case <- !is.null(opts$case) && nzchar(opts$case)
  has_ctrl <- !is.null(opts$control) && nzchar(opts$control)
  if (has_case && has_ctrl) {
    keep_t <- t_str %in% c(opts$case, opts$control)
    meta <- meta[keep_t, , drop = FALSE]
    t_str <- t_str[keep_t]
    ctrl_lbl <- opts$control
    case_lbl <- opts$case
  } else if (has_case && length(lvls_all) == 2L && (opts$case %in% lvls_all)) {
    case_lbl <- opts$case
    ctrl_lbl <- setdiff(lvls_all, opts$case)[[1L]]
    keep_t <- t_str %in% c(ctrl_lbl, case_lbl)
    meta <- meta[keep_t, , drop = FALSE]
    t_str <- t_str[keep_t]
  } else if (has_ctrl && length(lvls_all) == 2L && (opts$control %in% lvls_all)) {
    ctrl_lbl <- opts$control
    case_lbl <- setdiff(lvls_all, opts$control)[[1L]]
    keep_t <- t_str %in% c(ctrl_lbl, case_lbl)
    meta <- meta[keep_t, , drop = FALSE]
    t_str <- t_str[keep_t]
  } else {
    if (length(lvls_all) != 2L) fail("Binary EWAS requires exactly 2 levels (or specify both --case and --control).")
    ctrl_lbl <- lvls_all[[1L]]
    case_lbl <- lvls_all[[2L]]
    keep_t <- t_str %in% c(ctrl_lbl, case_lbl)
    meta <- meta[keep_t, , drop = FALSE]
    t_str <- t_str[keep_t]
  }
  meta$.trait <- ifelse(t_str == case_lbl, 1.0, 0.0)
  if (sum(meta$.trait == 1) < 2L || sum(meta$.trait == 0) < 2L) {
    fail(sprintf("Binary EWAS requires >= 2 samples per level; found %s=%d, %s=%d.",
                 case_lbl, sum(meta$.trait == 1), ctrl_lbl, sum(meta$.trait == 0)))
  }
  trait_label <- paste0(opts$trait_col, " (", case_lbl, " vs ", ctrl_lbl, ")")
}

warnings_out <- character(0)

# Parse optional covariates, dropping constant covariates that would break model.matrix
cov_safe <- character(0)
cov_kept_orig <- character(0)
if (length(opts$covariates) > 0L) {
  miss_c <- setdiff(opts$covariates, colnames(meta))
  if (length(miss_c) > 0L) fail(paste0("Covariates not found in metadata: ", paste(miss_c, collapse = ", ")))
  cand_safe <- make.names(opts$covariates, unique = TRUE)
  for (i in seq_along(opts$covariates)) {
    v <- meta[[opts$covariates[[i]]]]
    nv <- suppressWarnings(as.numeric(v))
    if (sum(!is.na(nv)) >= 0.85 * nrow(meta) && length(unique(nv[!is.na(nv)])) > 3L) {
      meta[[cand_safe[[i]]]] <- nv
    } else {
      meta[[cand_safe[[i]]]] <- as.factor(trimws(as.character(v)))
    }
  }
  meta <- meta[stats::complete.cases(meta[, c(".trait", cand_safe), drop = FALSE]), , drop = FALSE]
  for (i in seq_along(cand_safe)) {
    v <- meta[[cand_safe[[i]]]]
    n_uniq <- if (is.factor(v)) length(unique(as.character(v))) else length(unique(v[is.finite(v)]))
    if (n_uniq < 2L) {
      warnings_out <- c(warnings_out, sprintf("Dropped constant covariate '%s' (only %d unique value).", opts$covariates[[i]], n_uniq))
    } else {
      if (is.factor(v)) meta[[cand_safe[[i]]]] <- droplevels(v)
      cov_safe <- c(cov_safe, cand_safe[[i]])
      cov_kept_orig <- c(cov_kept_orig, opts$covariates[[i]])
    }
  }
}

use_samples <- meta[[scol]]
design_fml <- stats::as.formula(paste0("~ ", paste(c(".trait", cov_safe), collapse = " + ")))
design <- stats::model.matrix(design_fml, data = meta)

# First check whether .trait is strictly confounded with the covariates (order-invariant projection check)
if (length(cov_safe) > 0L) {
  cov_design <- stats::model.matrix(stats::as.formula(paste0("~ ", paste(cov_safe, collapse = " + "))), data = meta)
  trait_vec <- as.numeric(meta$.trait)
  trait_resid <- stats::lm.fit(cov_design, trait_vec)$residuals
  tss_trait <- sum((trait_vec - mean(trait_vec))^2)
  if (tss_trait == 0 || sum(trait_resid^2) / tss_trait < 1e-10) {
    fail("Trait column is completely confounded (collinear) with the supplied covariates; effect is unidentifiable.")
  }
}

# Detect and resolve remaining covariate-only collinearity (e.g., all K cell fractions summing to 1)
ne_cols <- limma::nonEstimable(design)
if (!is.null(ne_cols) && length(ne_cols) > 0L) {
  if (".trait" %in% ne_cols) {
    fail("Trait column is linearly collinear with the supplied covariates; remove confounded covariates.")
  }
  design <- design[, setdiff(colnames(design), ne_cols), drop = FALSE]
  warnings_out <- c(warnings_out, sprintf(
    "Dropped collinear design column(s): %s (e.g., cell-type proportions summing to 1).",
    paste(ne_cols, collapse = ", ")))
}

if (nrow(design) <= ncol(design) + 1L) {
  fail(sprintf("Insufficient residual degrees of freedom: n_samples=%d, n_params=%d.", nrow(design), ncol(design)))
}

m_sub <- m_mat[, use_samples, drop = FALSE]
b_sub <- beta_mat[, use_samples, drop = FALSE]

# Primary inference on homoscedastic M-values via limma empirical-Bayes
fit_m <- limma::eBayes(limma::lmFit(m_sub, design), robust = TRUE, trend = TRUE)
tt_m <- limma::topTable(fit_m, coef = ".trait", number = Inf, sort.by = "none")

# Biological effect size on beta-value scale using identical covariate adjustment
fit_b <- limma::lmFit(b_sub, design)
beta_eff <- fit_b$coefficients[rownames(tt_m), ".trait"]
beta_se <- (fit_b$stdev.unscaled[rownames(tt_m), ".trait"]) * fit_b$sigma[rownames(tt_m)]

# Genomic inflation factor (lambda_GC) & GC-adjusted p-values
p_raw <- pmax(1e-300, pmin(1, tt_m$P.Value))
chi2_obs <- stats::qchisq(p_raw, df = 1, lower.tail = FALSE)
lambda_gc <- stats::median(chi2_obs[is.finite(chi2_obs)], na.rm = TRUE) / stats::qchisq(0.5, df = 1)
gc_factor <- if (is.finite(lambda_gc)) max(1.0, lambda_gc) else 1.0
p_gc <- stats::pchisq(chi2_obs / gc_factor, df = 1, lower.tail = FALSE)

fdr_raw <- stats::p.adjust(p_raw, method = "BH")
bonf_raw <- stats::p.adjust(p_raw, method = "bonferroni")
fdr_gc <- stats::p.adjust(p_gc, method = "BH")

p_primary <- if (isTRUE(opts$gc_correct)) p_gc else p_raw
fdr_primary <- if (isTRUE(opts$gc_correct)) fdr_gc else fdr_raw

ewas_df <- data.frame(
  feature_id = rownames(tt_m),
  beta_effect = round(beta_eff, 6),
  beta_se = round(beta_se, 6),
  m_effect = round(tt_m$logFC, 5),
  t_stat = round(tt_m$t, 4),
  pvalue = signif(p_raw, 4),
  fdr = signif(fdr_raw, 4),
  bonferroni = signif(bonf_raw, 4),
  pvalue_gc = signif(p_gc, 4),
  fdr_gc = signif(fdr_gc, 4),
  significant = !is.na(fdr_primary) & (fdr_primary < opts$fdr_cutoff),
  stringsAsFactors = FALSE
)

# Attach genomic coordinates
coords <- parse_cpg_coords(ewas_df$feature_id)
ewas_df$chrom <- coords$chrom
ewas_df$pos <- coords$pos
if (!is.null(opts$probe_coords) && nzchar(opts$probe_coords) && file.exists(opts$probe_coords)) {
  pc <- read_table(opts$probe_coords)
  lc <- tolower(colnames(pc))
  id_i <- which(lc %in% c("probe_id", "cpg_id", "feature_id", "id"))[1L]
  ch_i <- which(lc %in% c("chrom", "chr", "chromosome"))[1L]
  po_i <- which(lc %in% c("pos", "start", "mapinfo"))[1L]
  if (is.na(id_i)) { ch_i <- 1L; po_i <- 2L; id_i <- if (ncol(pc) >= 4L) 4L else 1L }
  m_idx <- match(ewas_df$feature_id, as.character(pc[[id_i]]))
  ewas_df$chrom <- ifelse(is.na(ewas_df$chrom), as.character(pc[[ch_i]][m_idx]), ewas_df$chrom)
  ewas_df$pos <- ifelse(is.na(ewas_df$pos), suppressWarnings(as.integer(pc[[po_i]][m_idx])), ewas_df$pos)
}

ewas_df <- ewas_df[, c("feature_id", "chrom", "pos", "beta_effect", "beta_se", "m_effect",
                        "t_stat", "pvalue", "fdr", "bonferroni", "pvalue_gc", "fdr_gc", "significant")]
ewas_df <- ewas_df[order(ewas_df$pvalue), , drop = FALSE]

ewas_tsv <- file.path(opts$output_dir, "ewas_results.tsv")
write_tsv(ewas_df, ewas_tsv)

if (is.finite(lambda_gc) && lambda_gc > 1.15) {
  warnings_out <- c(warnings_out, sprintf(
    "Elevated genomic inflation (lambda_GC = %.3f > 1.15); check unmeasured confounders (cell composition, batch, smoking) or consider --gc_correct true.",
    lambda_gc))
} else if (is.finite(lambda_gc) && lambda_gc < 0.85) {
  warnings_out <- c(warnings_out, sprintf(
    "Deflated test statistics (lambda_GC = %.3f < 0.85); check for over-adjustment or collinear covariates.",
    lambda_gc))
}

summary_df <- data.frame(
  trait_col = opts$trait_col,
  trait_type = trait_type,
  n_samples = nrow(meta),
  n_tested = nrow(ewas_df),
  covariates = if (length(cov_kept_orig) > 0L) paste(cov_kept_orig, collapse = ",") else "none",
  lambda_gc = round(lambda_gc, 4),
  gc_applied = isTRUE(opts$gc_correct),
  n_fdr_sig = sum(ewas_df$fdr < opts$fdr_cutoff, na.rm = TRUE),
  n_bonferroni_sig = sum(ewas_df$bonferroni < 0.05, na.rm = TRUE),
  n_fdr_gc_sig = sum(ewas_df$fdr_gc < opts$fdr_cutoff, na.rm = TRUE),
  stringsAsFactors = FALSE
)
summary_tsv <- file.path(opts$output_dir, "ewas_summary.tsv")
write_tsv(summary_df, summary_tsv)

# 2-panel plot: Manhattan (or index) + QQ plot with 95% CI band
plot_df <- ewas_df[is.finite(ewas_df$pvalue), , drop = FALSE]
if (nrow(plot_df) == 0L) fail("No valid CpG association p-values produced after model fitting.")
plot_df$p_use <- if (isTRUE(opts$gc_correct)) plot_df$pvalue_gc else plot_df$pvalue
plot_df$neg_log10_p <- -log10(pmax(1e-300, plot_df$p_use))
bonf_line <- -log10(0.05 / max(1L, nrow(plot_df)))

has_coords <- sum(!is.na(plot_df$chrom) & !is.na(plot_df$pos)) >= 0.5 * nrow(plot_df)
if (has_coords) {
  m_df <- plot_df[!is.na(plot_df$chrom) & !is.na(plot_df$pos), , drop = FALSE]
  clean_chr <- sub("^chr", "", m_df$chrom, ignore.case = TRUE)
  chr_ord <- c(as.character(1:22), "X", "Y", "M", "MT")
  extra_chr <- setdiff(unique(clean_chr), chr_ord)
  m_df$chr_f <- factor(clean_chr, levels = c(intersect(chr_ord, unique(clean_chr)), sort(extra_chr)))
  m_df <- m_df[order(m_df$chr_f, m_df$pos), , drop = FALSE]

  # Build cumulative genomic positions
  chr_levels <- levels(m_df$chr_f)
  offsets <- numeric(length(chr_levels))
  names(offsets) <- chr_levels
  centers <- numeric(length(chr_levels))
  names(centers) <- chr_levels
  cur_off <- 0
  for (ch in chr_levels) {
    sub_p <- m_df$pos[m_df$chr_f == ch]
    offsets[[ch]] <- cur_off
    centers[[ch]] <- cur_off + (min(sub_p) + max(sub_p)) / 2
    cur_off <- cur_off + max(sub_p) + 1e6
  }
  m_df$cum_pos <- m_df$pos + offsets[as.character(m_df$chr_f)]
  m_df$chr_parity <- ifelse(as.integer(m_df$chr_f) %% 2L == 1L, "Odd", "Even")

  p_man <- ggplot2::ggplot(m_df, ggplot2::aes(x = cum_pos, y = neg_log10_p, color = chr_parity)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.75) +
    ggplot2::geom_hline(yintercept = bonf_line, linetype = "dashed", color = "#cc503e", linewidth = 0.6) +
    ggplot2::scale_color_manual(values = c("Odd" = "#1d6996", "Even" = "#5f4690"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = unname(centers), labels = names(centers)) +
    ggplot2::labs(
      title = paste0("EWAS Manhattan Plot: ", trait_label),
      subtitle = sprintf("n = %d | %d CpGs | FDR < %.2f: %d | Bonferroni: %d",
                         nrow(meta), nrow(ewas_df), opts$fdr_cutoff, summary_df$n_fdr_sig, summary_df$n_bonferroni_sig),
      x = "Chromosome", y = expression(-log[10](P-value))
    ) +
    theme_phi(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8))

  top_hits <- utils::head(m_df[order(m_df$p_use), , drop = FALSE], 6L)
  top_hits <- top_hits[top_hits$neg_log10_p >= bonf_line * 0.7, , drop = FALSE]
  if (nrow(top_hits) > 0L && requireNamespace("ggrepel", quietly = TRUE)) {
    p_man <- p_man + ggrepel::geom_text_repel(
      data = top_hits, ggplot2::aes(label = feature_id),
      size = 2.7, color = "#1e293b", max.overlaps = 10L
    )
  }
} else {
  plot_df$idx <- seq_len(nrow(plot_df))
  p_man <- ggplot2::ggplot(plot_df, ggplot2::aes(x = idx, y = neg_log10_p, color = significant)) +
    ggplot2::geom_point(size = 1.3, alpha = 0.75) +
    ggplot2::geom_hline(yintercept = bonf_line, linetype = "dashed", color = "#cc503e", linewidth = 0.6) +
    ggplot2::scale_color_manual(values = c("TRUE" = "#cc503e", "FALSE" = "#1d6996"), guide = "none") +
    ggplot2::labs(
      title = paste0("EWAS Association Profile: ", trait_label),
      subtitle = sprintf("n = %d | %d CpGs | FDR < %.2f: %d",
                         nrow(meta), nrow(ewas_df), opts$fdr_cutoff, summary_df$n_fdr_sig),
      x = "CpG Index (provide --probe_coords for genomic Manhattan)", y = expression(-log[10](P-value))
    ) +
    theme_phi(base_size = 10)
}

# QQ plot with exact Beta 95% confidence band
n_p <- nrow(plot_df)
obs_p <- sort(pmax(1e-300, plot_df$p_use))
i_seq <- seq_len(n_p)
qq_df <- data.frame(
  exp = -log10((i_seq - 0.5) / n_p),
  obs = -log10(obs_p),
  ci_low = -log10(stats::qbeta(0.975, i_seq, n_p - i_seq + 1L)),
  ci_high = -log10(stats::qbeta(0.025, i_seq, n_p - i_seq + 1L))
)
p_qq <- ggplot2::ggplot(qq_df, ggplot2::aes(x = exp, y = obs)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), fill = "#cbd5e1", alpha = 0.55) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#cc503e", linewidth = 0.7) +
  ggplot2::geom_point(size = 1.2, alpha = 0.75, color = "#1d6996") +
  ggplot2::annotate("text", x = max(qq_df$exp) * 0.05, y = max(qq_df$obs) * 0.94,
                    label = sprintf("lambda[GC] == %.3f", lambda_gc), parse = TRUE,
                    hjust = 0, size = 3.8, fontface = "bold") +
  ggplot2::labs(
    title = "QQ Plot",
    x = expression(Expected ~ -log[10](P)),
    y = expression(Observed ~ -log[10](P))
  ) +
  theme_phi(base_size = 10)

combined <- p_man + p_qq + patchwork::plot_layout(widths = c(1.55, 1.0))
fig_path <- file.path(opts$output_dir, "meth_ewas.png")
save_ggplot(combined, fig_path, width = 12.0, height = 5.0)

art1 <- write_artifact(ewas_tsv, "meth_ewas", "EWAS CpG Association Results", inputs = opts$matrix)
art2 <- write_artifact(summary_tsv, "meth_ewas", "EWAS QC & Inflation Summary", inputs = opts$matrix)

emit(list(
  status = "ok",
  tool = "meth_ewas",
  trait_col = opts$trait_col,
  trait_type = trait_type,
  n_samples = nrow(meta),
  n_tested = nrow(ewas_df),
  lambda_gc = round(lambda_gc, 4),
  gc_applied = isTRUE(opts$gc_correct),
  n_fdr_sig = summary_df$n_fdr_sig,
  n_bonferroni_sig = summary_df$n_bonferroni_sig,
  n_fdr_gc_sig = summary_df$n_fdr_gc_sig,
  top_hits = utils::head(ewas_df, 10L),
  ewas_tsv = normalizePath(ewas_tsv, mustWork = FALSE),
  summary_tsv = normalizePath(summary_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2),
  warnings = as.list(warnings_out)
))
