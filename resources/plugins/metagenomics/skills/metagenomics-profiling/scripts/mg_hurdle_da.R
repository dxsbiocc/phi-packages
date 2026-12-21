#!/usr/bin/env Rscript
# mg_hurdle_da.R — Compositionally-aware two-part Hurdle differential analysis
# (Differential Prevalence + Conditional Positive Abundance) for microbiome data.
#
# Methodological References:
#   1. Nickols WA, Kuntz T, Shen J, Maharjan S, Mallick H, Franzosa EA,
#      Thompson KN, Nearing JT, Huttenhower C. "MaAsLin 3: refining and extending
#      generalized multivariable linear models for meta-omic association discovery."
#      Nature Methods 23(3):554-564 (2026). doi:10.1038/s41592-025-02923-9.
#      -> Two-part hurdle decomposition into logistic prevalence (presence/absence)
#         and conditional log2 positive-abundance linear regression, plus
#         median-coefficient compositionality bias correction.
#   2. Pelto J, et al. "Elementary methods provide more replicable results in
#      microbial differential abundance analysis." Briefings in Bioinformatics
#      26:bbaf130 (2025). doi:10.1093/bib/bbaf130.
#      -> Differential prevalence analysis (DPA) alongside positive-abundance testing.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV (counts or relative abundance)"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata (default sample)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Primary exposure/condition column in metadata (required)"),
  list(flag = "--case", dest = "case", type = "character", default = NULL,
       help = "Target / case group level in group_col (optional; defaults to 2nd sorted level)"),
  list(flag = "--control", dest = "control", type = "character", default = NULL,
       help = "Reference / control group level in group_col (optional; defaults to 1st sorted level)"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Optional comma-separated confounding covariates"),
  list(flag = "--min_prevalence", dest = "min_prevalence", type = "double", default = 0.1,
       help = "Minimum sample prevalence fraction to retain a taxon (default 0.1)"),
  list(flag = "--min_nonzero", dest = "min_nonzero", type = "integer", default = 6L,
       help = "Minimum non-zero samples required to fit positive-abundance model (default 6)"),
  list(flag = "--presence_thresh", dest = "presence_thresh", type = "double", default = 0.0,
       help = "Abundance threshold strictly above which a taxon is considered present (default 0.0)"),
  list(flag = "--absolute_abundance", dest = "absolute_abundance", type = "logical", default = FALSE,
       help = "Set true if input is already absolute abundance (disables median compositionality shift)"),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "BH FDR significance threshold (default 0.05)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/hurdle_da",
       help = "Output directory")
), description = "MaAsLin 3-style two-part Hurdle microbiome DA (Prevalence + Positive Abundance)")

if (is.null(opts$input) || !nzchar(opts$input)) fail("Missing required --input")
if (is.null(opts$metadata) || !nzchar(opts$metadata)) fail("Missing required --metadata")
if (is.null(opts$group_col) || !nzchar(opts$group_col)) fail("Missing required --group_col")
if (!is.finite(opts$min_prevalence) || opts$min_prevalence < 0 || opts$min_prevalence >= 1) {
  fail("--min_prevalence must be in [0, 1).")
}
if (!is.finite(opts$min_nonzero) || opts$min_nonzero < 4L) fail("--min_nonzero must be >= 4.")
if (!is.finite(opts$presence_thresh) || opts$presence_thresh < 0) fail("--presence_thresh must be >= 0.")
if (!is.finite(opts$fdr_cutoff) || opts$fdr_cutoff <= 0 || opts$fdr_cutoff > 1) fail("--fdr_cutoff must be in (0, 1].")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- load_metadata(opts$metadata, opts$sample_col)
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col not found in metadata: ", opts$group_col))

shared <- intersect(colnames(mat), rownames(meta))
if (length(shared) < 6L) fail("Need at least 6 shared samples between abundance matrix and metadata.")
mat <- mat[, shared, drop = FALSE]
meta <- meta[shared, , drop = FALSE]

grp_raw <- trimws(as.character(meta[[opts$group_col]]))
valid_g <- !is.na(grp_raw) & nzchar(grp_raw) & !(tolower(grp_raw) %in% c("na", "nan", "null"))
mat <- mat[, valid_g, drop = FALSE]
meta <- meta[valid_g, , drop = FALSE]
grp_raw <- grp_raw[valid_g]

levels_avail <- sort(unique(grp_raw))
if (length(levels_avail) < 2L) fail("group_col must have at least 2 non-empty levels.")

ctrl_lvl <- if (!is.null(opts$control) && nzchar(opts$control)) trimws(opts$control) else levels_avail[[1L]]
case_lvl <- if (!is.null(opts$case) && nzchar(opts$case)) trimws(opts$case) else {
  rem <- setdiff(levels_avail, ctrl_lvl)
  if (length(rem) == 0L) fail("Could not determine distinct --case level.")
  rem[[1L]]
}
if (identical(ctrl_lvl, case_lvl)) fail("--case and --control must be distinct.")
if (!(ctrl_lvl %in% levels_avail)) fail(paste0("--control level not found: ", ctrl_lvl))
if (!(case_lvl %in% levels_avail)) fail(paste0("--case level not found: ", case_lvl))

keep_two <- grp_raw %in% c(ctrl_lvl, case_lvl)
mat <- mat[, keep_two, drop = FALSE]
meta <- meta[keep_two, , drop = FALSE]
grp_bin <- as.integer(trimws(as.character(meta[[opts$group_col]])) == case_lvl)

n_case <- sum(grp_bin == 1L)
n_ctrl <- sum(grp_bin == 0L)
if (n_case < 3L || n_ctrl < 3L) {
  fail(paste0("Need >= 3 samples per group; found ", n_case, " '", case_lvl, "' and ", n_ctrl, " '", ctrl_lvl, "'."))
}

covs <- split_csv_arg(opts$covariates)
covs <- covs[covs %in% colnames(meta)]
covs <- setdiff(covs, opts$group_col)

# Build clean covariate data frame (normalize blank/NA-like strings to NA)
df_base <- data.frame(.exposure = grp_bin, stringsAsFactors = FALSE)
kept_covs <- character(0)
for (cv in covs) {
  v_chr <- trimws(as.character(meta[[cv]]))
  v_chr[!nzchar(v_chr) | tolower(v_chr) %in% c("na", "nan", "null", "none")] <- NA_character_
  if (all(is.na(v_chr))) next
  num_v <- suppressWarnings(as.numeric(v_chr))
  non_na_frac <- mean(!is.na(num_v[!is.na(v_chr)]))
  if (is.finite(non_na_frac) && non_na_frac >= 0.9 && length(unique(num_v[!is.na(num_v)])) > 1L) {
    df_base[[cv]] <- num_v
    kept_covs <- c(kept_covs, cv)
  } else {
    fv <- factor(v_chr)
    if (nlevels(fv) >= 2L) {
      df_base[[cv]] <- fv
      kept_covs <- c(kept_covs, cv)
    }
  }
}

# Drop samples with missing covariate values
complete_cov <- stats::complete.cases(df_base)
if (sum(complete_cov) < 6L) fail("Fewer than 6 samples remain after removing missing covariates.")
mat <- mat[, complete_cov, drop = FALSE]
df_base <- droplevels(df_base[complete_cov, , drop = FALSE])
grp_bin <- df_base$.exposure
n_case <- sum(grp_bin == 1L)
n_ctrl <- sum(grp_bin == 0L)
if (n_case < 3L || n_ctrl < 3L) fail("Fewer than 3 samples per group remain after dropping missing covariates.")

warnings_list <- character(0)

# Guard non-finite entries and zero-depth samples before normalization
mat[!is.finite(mat)] <- 0.0
mat <- pmax(mat, 0.0)
col_sums <- colSums(mat)
if (any(col_sums <= 0)) {
  n_zero_s <- sum(col_sums <= 0)
  warnings_list <- c(warnings_list, paste0("Dropped ", n_zero_s, " zero-sum sample(s) prior to Hurdle analysis."))
  keep_nz <- col_sums > 0
  mat <- mat[, keep_nz, drop = FALSE]
  df_base <- droplevels(df_base[keep_nz, , drop = FALSE])
  grp_bin <- df_base$.exposure
  n_case <- sum(grp_bin == 1L)
  n_ctrl <- sum(grp_bin == 0L)
  if (n_case < 3L || n_ctrl < 3L) fail("Fewer than 3 non-zero samples per group remain.")
}

# Normalize to relative abundance via TSS unless --absolute_abundance is TRUE
val_kind <- infer_value_kind(mat)
abund_mat <- if (isTRUE(opts$absolute_abundance)) {
  mat
} else if (val_kind == "percentage") {
  mat / 100.0
} else if (val_kind == "relative") {
  mat
} else {
  to_relative(mat)
}
abund_mat[!is.finite(abund_mat)] <- 0.0

pres_mat <- is.finite(abund_mat) & (abund_mat > opts$presence_thresh)
prev_vec <- rowMeans(pres_mat)
keep_taxa <- which(is.finite(prev_vec) & (prev_vec >= opts$min_prevalence))
if (length(keep_taxa) == 0L) {
  fail(paste0("No taxa passed --min_prevalence ", opts$min_prevalence, "."))
}

abund_mat <- abund_mat[keep_taxa, , drop = FALSE]
pres_mat <- pres_mat[keep_taxa, , drop = FALSE]
taxa_names <- rownames(abund_mat)
n_taxa <- length(taxa_names)
n_samples <- ncol(abund_mat)

bt_quote <- function(nm) paste0("`", gsub("`", "", nm, fixed = TRUE), "`")

# --- Channel 1: Differential Prevalence (Logistic Hurdle + Separation Guard) ---
prev_rows <- vector("list", n_taxa)
for (i in seq_len(n_taxa)) {
  pr <- as.integer(pres_mat[i, ])
  n_pos <- sum(pr == 1L)
  prev_case <- mean(pr[grp_bin == 1L])
  prev_ctrl <- mean(pr[grp_bin == 0L])
  prev_all <- n_pos / n_samples

  beta_p <- NA_real_; se_p <- NA_real_; z_p <- NA_real_; pval_p <- NA_real_
  method_p <- "glm_binomial"; sep_flag <- FALSE

  if (n_pos > 0L && n_pos < n_samples) {
    d_fit <- droplevels(df_base)
    d_fit$.present <- pr
    active_terms <- ".exposure"
    for (cv in kept_covs) {
      if (length(unique(d_fit[[cv]])) >= 2L) active_terms <- c(active_terms, bt_quote(cv))
    }
    f_use <- stats::as.formula(paste(".present ~", paste(active_terms, collapse = " + ")))
    fit <- tryCatch(
      suppressWarnings(stats::glm(f_use, data = d_fit, family = stats::binomial())),
      error = function(e) NULL
    )
    need_fallback <- TRUE
    if (!is.null(fit) && isTRUE(fit$converged)) {
      sm <- summary(fit)$coefficients
      if (".exposure" %in% rownames(sm)) {
        b0 <- unname(sm[".exposure", 1L])
        s0 <- unname(sm[".exposure", 2L])
        p0 <- unname(sm[".exposure", 4L])
        if (is.finite(b0) && is.finite(s0) && s0 > 0 && is.finite(p0) && abs(b0) <= 10 && s0 <= 10) {
          beta_p <- b0; se_p <- s0; z_p <- b0 / s0; pval_p <- p0
          need_fallback <- FALSE
        }
      }
    }
    if (need_fallback) {
      sep_flag <- TRUE
      # Haldane-Anscombe 0.5-corrected log-OR + Fisher exact test fallback
      a11 <- sum(pr == 1L & grp_bin == 1L)
      a10 <- sum(pr == 0L & grp_bin == 1L)
      a01 <- sum(pr == 1L & grp_bin == 0L)
      a00 <- sum(pr == 0L & grp_bin == 0L)
      beta_p <- log(((a11 + 0.5) * (a00 + 0.5)) / ((a10 + 0.5) * (a01 + 0.5)))
      se_p <- sqrt(1 / (a11 + 0.5) + 1 / (a10 + 0.5) + 1 / (a01 + 0.5) + 1 / (a00 + 0.5))
      z_p <- beta_p / se_p
      pval_p <- stats::fisher.test(matrix(c(a11, a10, a01, a00), nrow = 2L))$p.value
      method_p <- "fisher_separation_fallback"
    }
  } else {
    method_p <- "ubiquitous_or_absent"
  }

  prev_rows[[i]] <- data.frame(
    taxon = taxa_names[[i]],
    n_present = n_pos,
    prev_all = round(prev_all, 4),
    prev_case = round(prev_case, 4),
    prev_control = round(prev_ctrl, 4),
    diff_prev = round(prev_case - prev_ctrl, 4),
    log_or_prev = round(beta_p, 4),
    se_prev = round(se_p, 4),
    z_prev = round(z_p, 4),
    pvalue_prev = pval_p,
    separation_fallback = sep_flag,
    prev_model = method_p,
    stringsAsFactors = FALSE
  )
}
prev_df <- do.call(rbind, prev_rows)
prev_df$fdr_prev <- stats::p.adjust(prev_df$pvalue_prev, method = "BH")

# --- Channel 2: Conditional Positive Abundance (Log2 LM + MaAsLin 3 Median Shift) ---
abun_rows <- vector("list", n_taxa)
raw_betas <- rep(NA_real_, n_taxa)
raw_ses <- rep(NA_real_, n_taxa)
raw_dfs <- rep(NA_real_, n_taxa)

for (i in seq_len(n_taxa)) {
  pos_idx <- which(pres_mat[i, ])
  n_pos <- length(pos_idx)
  n_pos_case <- sum(grp_bin[pos_idx] == 1L)
  n_pos_ctrl <- sum(grp_bin[pos_idx] == 0L)

  mean_pos_case <- if (n_pos_case > 0L) mean(log2(abund_mat[i, pos_idx[grp_bin[pos_idx] == 1L]])) else NA_real_
  mean_pos_ctrl <- if (n_pos_ctrl > 0L) mean(log2(abund_mat[i, pos_idx[grp_bin[pos_idx] == 0L]])) else NA_real_

  b_raw <- NA_real_; s_raw <- NA_real_; df_res <- NA_real_
  if (n_pos >= opts$min_nonzero && n_pos_case >= 2L && n_pos_ctrl >= 2L) {
    d_sub <- droplevels(df_base[pos_idx, , drop = FALSE])
    d_sub$.log2_abund <- log2(abund_mat[i, pos_idx])
    active_terms <- ".exposure"
    for (cv in kept_covs) {
      if (length(unique(d_sub[[cv]])) >= 2L) active_terms <- c(active_terms, bt_quote(cv))
    }
    f_use <- stats::as.formula(paste(".log2_abund ~", paste(active_terms, collapse = " + ")))
    fit <- tryCatch(stats::lm(f_use, data = d_sub), error = function(e) NULL)
    if (!is.null(fit) && fit$df.residual >= 2L) {
      sm <- summary(fit)$coefficients
      if (".exposure" %in% rownames(sm) && is.finite(sm[".exposure", 1L]) && is.finite(sm[".exposure", 2L]) && sm[".exposure", 2L] > 0) {
        b_raw <- unname(sm[".exposure", 1L])
        s_raw <- unname(sm[".exposure", 2L])
        df_res <- fit$df.residual
      }
    }
  }
  raw_betas[[i]] <- b_raw
  raw_ses[[i]] <- s_raw
  raw_dfs[[i]] <- df_res

  abun_rows[[i]] <- data.frame(
    taxon = taxa_names[[i]],
    n_pos_total = n_pos,
    n_pos_case = n_pos_case,
    n_pos_control = n_pos_ctrl,
    mean_log2_pos_case = round(mean_pos_case, 4),
    mean_log2_pos_control = round(mean_pos_ctrl, 4),
    beta_raw_log2 = round(b_raw, 4),
    se_abund = round(s_raw, 4),
    df_abund = df_res,
    stringsAsFactors = FALSE
  )
}
abun_df <- do.call(rbind, abun_rows)

# MaAsLin 3 median-coefficient compositionality correction (Nickols et al., Nat Methods 2026)
valid_b <- is.finite(raw_betas) & is.finite(raw_ses) & raw_ses > 0
n_valid_b <- sum(valid_b)
median_shift <- 0.0
var_median_shift <- 0.0
if (!isTRUE(opts$absolute_abundance) && n_valid_b >= 5L) {
  median_shift <- stats::median(raw_betas[valid_b])
  # Asymptotic variance of sample median: (pi / 2) * var(beta) / M (conservative compositional uncertainty)
  var_median_shift <- (pi / 2.0) * stats::var(raw_betas[valid_b]) / n_valid_b
} else if (!isTRUE(opts$absolute_abundance) && n_valid_b < 5L) {
  warnings_list <- c(warnings_list,
    paste0("Only ", n_valid_b, " taxa had valid positive-abundance models (<5); skipped median compositionality shift."))
}

beta_comp <- raw_betas - median_shift
se_comp <- sqrt(raw_ses^2 + var_median_shift)
t_comp <- beta_comp / se_comp
pval_abun <- ifelse(valid_b, 2.0 * stats::pt(abs(t_comp), df = pmax(raw_dfs, 1), lower.tail = FALSE), NA_real_)
fdr_abun <- stats::p.adjust(pval_abun, method = "BH")

abun_df$median_comp_shift <- round(median_shift, 4)
abun_df$beta_comp_log2 <- round(beta_comp, 4)
abun_df$se_comp <- round(se_comp, 4)
abun_df$t_abund <- round(t_comp, 4)
abun_df$pvalue_abund <- pval_abun
abun_df$fdr_abund <- fdr_abun

# --- Combine both Hurdle channels (1-to-1 aligned to taxa_names) ---
comb_df <- cbind(prev_df, abun_df[, setdiff(colnames(abun_df), "taxon"), drop = FALSE])
sig_p <- is.finite(comb_df$fdr_prev) & (comb_df$fdr_prev < opts$fdr_cutoff)
sig_a <- is.finite(comb_df$fdr_abund) & (comb_df$fdr_abund < opts$fdr_cutoff)

comb_df$mechanism <- ifelse(
  sig_p & sig_a,
  ifelse(sign(comb_df$log_or_prev) == sign(comb_df$beta_comp_log2), "Concordant (Both)", "Discordant (Both)"),
  ifelse(sig_p, "Prevalence-only", ifelse(sig_a, "Abundance-only", "NS"))
)
comb_df$min_fdr <- pmin(
  ifelse(is.finite(comb_df$fdr_prev), comb_df$fdr_prev, 1.0),
  ifelse(is.finite(comb_df$fdr_abund), comb_df$fdr_abund, 1.0)
)
comb_df <- comb_df[order(comb_df$min_fdr, -abs(ifelse(is.finite(comb_df$beta_comp_log2), comb_df$beta_comp_log2, 0))), ]
rownames(comb_df) <- NULL

prev_tsv <- file.path(opts$output_dir, "hurdle_prevalence.tsv")
abun_tsv <- file.path(opts$output_dir, "hurdle_abundance.tsv")
comb_tsv <- file.path(opts$output_dir, "hurdle_combined.tsv")
data.table::fwrite(prev_df, file = prev_tsv, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(abun_df, file = abun_tsv, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(comb_df, file = comb_tsv, sep = "\t", na = "NA", quote = FALSE)

# --- 2-panel publication-grade figure ---
plot_df <- comb_df
plot_df$x_abun <- ifelse(is.finite(plot_df$beta_comp_log2), plot_df$beta_comp_log2, 0)
plot_df$y_prev <- ifelse(is.finite(plot_df$log_or_prev), plot_df$log_or_prev, 0)
plot_df$mechanism <- factor(
  plot_df$mechanism,
  levels = c("Concordant (Both)", "Prevalence-only", "Abundance-only", "Discordant (Both)", "NS")
)

pal_mech <- c(
  "Concordant (Both)" = "#C0392B",
  "Prevalence-only" = "#1B4F72",
  "Abundance-only" = "#1E8449",
  "Discordant (Both)" = "#7D3C98",
  "NS" = "#CBD5E1"
)

label_df <- head(plot_df[plot_df$mechanism != "NS", , drop = FALSE], 12L)

p_scatter <- ggplot(plot_df, aes(x = x_abun, y = y_prev, color = mechanism)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_point(aes(size = prev_all), alpha = 0.8) +
  scale_color_manual(values = pal_mech, drop = FALSE) +
  scale_size_continuous(range = c(1.5, 4.5), name = "Prevalence") +
  labs(
    title = paste0("Two-Part Hurdle DA: ", case_lvl, " vs ", ctrl_lvl),
    subtitle = sprintf("n=%d (%s=%d, %s=%d) | Median comp. shift = %.3f | FDR < %.2g",
                       n_samples, case_lvl, n_case, ctrl_lvl, n_ctrl, median_shift, opts$fdr_cutoff),
    x = "Positive Abundance Effect (Comp.-Adjusted log2FC)",
    y = "Prevalence Effect (log Odds Ratio)",
    color = "Association Type"
  ) +
  theme_phi(base_size = 10)

if (nrow(label_df) > 0L) {
  p_scatter <- p_scatter +
    ggrepel::geom_text_repel(
      data = label_df, aes(label = taxon),
      size = 2.9, max.overlaps = 15, show.legend = FALSE
    )
}

fig_png <- file.path(opts$output_dir, "hurdle_da_overview.png")
invisible(save_png(p_scatter, fig_png, width = 8.4, height = 6.2, dpi = 300))

write_artifact(comb_tsv, tool = "mg_hurdle_da.R", title = "Microbiome Hurdle DA (Combined)", inputs = c(opts$input, opts$metadata))
write_artifact(prev_tsv, tool = "mg_hurdle_da.R", title = "Microbiome Differential Prevalence", inputs = c(opts$input, opts$metadata))
write_artifact(abun_tsv, tool = "mg_hurdle_da.R", title = "Microbiome Conditional Positive Abundance", inputs = c(opts$input, opts$metadata))
write_artifact(fig_png, tool = "mg_hurdle_da.R", title = "Hurdle DA Overview Plot", inputs = c(opts$input, opts$metadata))

n_sig_prev <- sum(sig_p)
n_sig_abun <- sum(sig_a)
n_sig_any <- sum(sig_p | sig_a)

emit(list(
  tool = "mg_hurdle_da.R",
  input = opts$input,
  metadata = opts$metadata,
  value_kind = val_kind,
  group_col = opts$group_col,
  case = case_lvl,
  control = ctrl_lvl,
  covariates = kept_covs,
  n_samples = n_samples,
  n_case = n_case,
  n_control = n_ctrl,
  n_taxa_tested = n_taxa,
  median_compositionality_shift = round(median_shift, 5),
  absolute_abundance = isTRUE(opts$absolute_abundance),
  n_sig_prevalence = n_sig_prev,
  n_sig_abundance = n_sig_abun,
  n_sig_any = n_sig_any,
  mechanism_counts = as.list(table(comb_df$mechanism)),
  top_hits = head(comb_df[comb_df$mechanism != "NS", , drop = FALSE], 15L),
  warnings = as.list(warnings_list),
  tables = list(
    combined = comb_tsv,
    prevalence = prev_tsv,
    abundance = abun_tsv
  ),
  figures = list(overview = fig_png)
))
