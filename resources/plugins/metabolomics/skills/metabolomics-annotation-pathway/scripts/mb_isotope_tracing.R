#!/usr/bin/env Rscript
# mb_isotope_tracing.R — Stable Isotope-Resolved Metabolomics (SIRM / 13C / 15N)
# Natural-Abundance MID Correction, Fractional Contribution & Flux Shift Analysis.
#
# Methodological References:
#   1. Fernandez CA, Des Rosiers C, Previs SF, David F, Brunengraber H.
#      "Correction of 13C mass isotopomer distributions for natural stable isotope
#      abundance." Journal of Mass Spectrometry 31(3):255-262 (1996).
#      doi:10.1002/(SICI)1096-9888(199603)31:3<255::AID-JMS290>3.0.CO;2-3.
#      -> Exact binomial natural-abundance correction matrix inversion for MID.
#   2. Su X, Lu W, Rabinowitz JD. "Metabolite Spectral Accuracy on Orbitraps" &
#      "AccuCor: Isotope Natural Abundance Correction." Analytical Chemistry
#      89(11):5940-5948 (2017). doi:10.1021/acs.analchem.7b00396.
#      -> Natural 13C (1.07%) / 15N (0.368%) / 2H (0.0115%) isotope correction
#         and non-negative MID renormalization.
#   3. Buescher JM, Antoniewicz MR, Boros LG, Burgess SC, Brunengraber H, Clish CB,
#      et al. "A roadmap for interpreting 13C metabolite labeling patterns from cells."
#      Current Opinion in Biotechnology 34:189-201 (2015).
#      doi:10.1016/j.copbio.2015.02.003.
#      -> Fractional Contribution (FC = sum(k * m_k) / N) and M+0 depletion flux metrics.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

opts <- parse_cli_args(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Isotopologue intensity table TSV/CSV (metabolite, isotopologue [e.g. M+0/0], optional n_atoms, plus sample columns)"),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE,
       help = "Sample metadata TSV/CSV (sample, condition)"),
  list(flag = "--metabolite_col", dest = "metabolite_col", type = "character", default = "metabolite",
       help = "Metabolite name column in input (default metabolite)"),
  list(flag = "--isotopologue_col", dest = "isotopologue_col", type = "character", default = "isotopologue",
       help = "Isotopologue label column (e.g. M+0, M+1, m2, or integer 0, 1, 2; default isotopologue)"),
  list(flag = "--n_atoms_col", dest = "n_atoms_col", type = "character", default = NULL,
       help = "Optional column giving total labelable atoms N per metabolite (inferred from max M+k if omitted)"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition",
       help = "Condition/group column in metadata (default condition)"),
  list(flag = "--case", dest = "case", type = "character", default = NULL,
       help = "Target / treatment condition level (defaults to 2nd sorted level)"),
  list(flag = "--control", dest = "control", type = "character", default = NULL,
       help = "Reference / control condition level (defaults to 1st sorted level)"),
  list(flag = "--tracer", dest = "tracer", type = "character", default = "13C",
       help = "Stable isotope tracer: 13C (1.07% nat), 15N (0.368% nat), or 2H (0.0115% nat)"),
  list(flag = "--correct_natural", dest = "correct_natural", type = "logical", default = TRUE,
       help = "Apply Fernandez/AccuCor natural isotope abundance matrix correction (default true)"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05,
       help = "BH FDR threshold for differential fractional contribution (default 0.05)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for MID, fractional contribution, diff stats, and overview PNG")
), description = "SIRM 13C/15N/2H natural-abundance MID correction and fractional contribution flux analysis")

tracer_val <- toupper(trimws(opts$tracer))
nat_abund_map <- c("13C" = 0.0107, "15N" = 0.00368, "2H" = 0.000115)
if (!(tracer_val %in% names(nat_abund_map))) {
  fail("--tracer must be one of: 13C, 15N, 2H.")
}
p_nat <- unname(nat_abund_map[[tracer_val]])
if (!is.finite(opts$fdr) || opts$fdr <= 0 || opts$fdr > 1) fail("--fdr must be in (0, 1].")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

df_in <- read_table_auto(opts$input)
meta <- read_table_auto(opts$metadata)

if (!(opts$metabolite_col %in% colnames(df_in))) fail(paste0("metabolite_col not found: ", opts$metabolite_col))
if (!(opts$isotopologue_col %in% colnames(df_in))) fail(paste0("isotopologue_col not found: ", opts$isotopologue_col))

scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
if (!(scol %in% colnames(meta))) fail(paste0("sample_col not found in metadata: ", scol))
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col not found in metadata: ", opts$group_col))

warnings_list <- character(0)
meta[[scol]] <- trimws(as.character(meta[[scol]]))
if (any(duplicated(meta[[scol]]))) {
  warnings_list <- c(warnings_list, "Duplicate sample IDs in metadata; retained first occurrence.")
  meta <- meta[!duplicated(meta[[scol]]), , drop = FALSE]
}
meta[[opts$group_col]] <- trimws(as.character(meta[[opts$group_col]]))
valid_g <- !is.na(meta[[opts$group_col]]) & nzchar(meta[[opts$group_col]]) &
  !(tolower(meta[[opts$group_col]]) %in% c("na", "nan", "null"))
meta <- meta[valid_g, , drop = FALSE]

levels_avail <- sort(unique(meta[[opts$group_col]]))
if (length(levels_avail) < 2L) fail("group_col must have at least 2 distinct levels.")
ctrl_lvl <- if (!is.null(opts$control) && nzchar(opts$control)) trimws(opts$control) else levels_avail[[1L]]
case_lvl <- if (!is.null(opts$case) && nzchar(opts$case)) trimws(opts$case) else {
  rem <- setdiff(levels_avail, ctrl_lvl)
  if (length(rem) == 0L) fail("Could not determine distinct --case level.")
  rem[[1L]]
}
if (identical(ctrl_lvl, case_lvl)) fail("--case and --control must be distinct.")
if (!(ctrl_lvl %in% levels_avail)) fail(paste0("--control not found: ", ctrl_lvl))
if (!(case_lvl %in% levels_avail)) fail(paste0("--case not found: ", case_lvl))

meta <- meta[meta[[opts$group_col]] %in% c(ctrl_lvl, case_lvl), , drop = FALSE]
ignore_cols <- c(opts$metabolite_col, opts$isotopologue_col)
if (!is.null(opts$n_atoms_col) && nzchar(opts$n_atoms_col) && opts$n_atoms_col %in% colnames(df_in)) {
  ignore_cols <- c(ignore_cols, opts$n_atoms_col)
}
shared <- intersect(meta[[scol]], setdiff(colnames(df_in), ignore_cols))
if (length(shared) < 4L) fail("Need >= 4 shared samples (>= 2 per condition) between input and metadata.")
meta <- meta[match(shared, meta[[scol]]), , drop = FALSE]
grp_vec <- meta[[opts$group_col]]
n_case <- sum(grp_vec == case_lvl)
n_ctrl <- sum(grp_vec == ctrl_lvl)
if (n_case < 2L || n_ctrl < 2L) fail("Need >= 2 replicates per condition for isotope tracing comparison.")

# Parse non-negative isotopologue shift k (accepts "M+0", "M+2", "m1", "C13_3", or integer 0, 1, 2; rejects negatives)
parse_iso_k <- function(x) {
  s <- trimws(as.character(x))
  is_neg <- grepl("^-[0-9]+$", s) | grepl("[Mm]-[0-9]+$", s)
  num_str <- ifelse(
    grepl("^[0-9]+$", s), s,
    ifelse(grepl("[^0-9][0-9]+$", s), sub("^.*[^0-9]([0-9]+)$", "\\1", s), NA_character_)
  )
  out <- suppressWarnings(as.integer(num_str))
  out[is_neg] <- NA_integer_
  out
}

metab_vec <- trimws(as.character(df_in[[opts$metabolite_col]]))
iso_k <- parse_iso_k(df_in[[opts$isotopologue_col]])
valid_rows <- !is.na(metab_vec) & nzchar(metab_vec) & is.finite(iso_k) & iso_k >= 0L
if (sum(valid_rows) < 2L) fail("No valid metabolite/isotopologue rows parsed from input.")
df_in <- df_in[valid_rows, , drop = FALSE]
metab_vec <- metab_vec[valid_rows]
iso_k <- iso_k[valid_rows]

int_mat <- matrix(
  suppressWarnings(as.numeric(as.matrix(df_in[, shared, drop = FALSE]))),
  nrow = nrow(df_in),
  ncol = length(shared),
  dimnames = list(NULL, shared)
)
int_mat[!is.finite(int_mat) | int_mat < 0] <- 0.0

n_atoms_user <- if (!is.null(opts$n_atoms_col) && nzchar(opts$n_atoms_col) && opts$n_atoms_col %in% colnames(df_in)) {
  suppressWarnings(as.integer(df_in[[opts$n_atoms_col]]))
} else {
  rep(NA_integer_, nrow(df_in))
}

# Build exact (N+1) x (N+1) lower-triangular natural-abundance binomial correction matrix
build_nat_matrix <- function(N, p) {
  m <- matrix(0.0, nrow = N + 1L, ncol = N + 1L)
  for (j in 0:N) {
    rem <- N - j
    for (i in j:N) {
      m[i + 1L, j + 1L] <- stats::dbinom(i - j, size = rem, prob = p)
    }
  }
  m
}

metabs <- sort(unique(metab_vec))
mid_rows <- list()
fc_rows <- list()
diff_rows <- list()

safe_mean <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) == 0L) NA_real_ else mean(v)
}

for (mb in metabs) {
  r_idx <- which(metab_vec == mb)
  ks <- iso_k[r_idx]
  n_max_obs <- max(ks)
  n_u <- n_atoms_user[r_idx]
  n_u <- n_u[is.finite(n_u) & n_u >= 1L]
  if (length(n_u) > 0L) {
    N_atoms <- as.integer(n_u[[1L]])
    if (n_max_obs > N_atoms) {
      warnings_list <- c(warnings_list,
        paste0("Metabolite '", mb, "': ignored isotopologue(s) with k > n_atoms (", N_atoms, ")."))
    }
  } else {
    N_atoms <- as.integer(n_max_obs)
  }
  if (N_atoms < 1L) next

  # Aggregate intensities into full 0..N_atoms vector per sample (summing any duplicate M+k rows)
  obs_mat <- matrix(0.0, nrow = N_atoms + 1L, ncol = length(shared),
                    dimnames = list(paste0("M+", 0:N_atoms), shared))
  for (rr in seq_along(r_idx)) {
    k_val <- ks[[rr]]
    if (k_val <= N_atoms) {
      obs_mat[k_val + 1L, ] <- obs_mat[k_val + 1L, ] + int_mat[r_idx[[rr]], ]
    }
  }

  C_mat <- if (isTRUE(opts$correct_natural)) build_nat_matrix(N_atoms, p_nat) else diag(N_atoms + 1L)

  corr_mid <- matrix(NA_real_, nrow = N_atoms + 1L, ncol = length(shared),
                     dimnames = list(paste0("M+", 0:N_atoms), shared))
  fc_vec <- rep(NA_real_, length(shared))
  lbl_vec <- rep(NA_real_, length(shared))

  for (j in seq_along(shared)) {
    y_obs <- obs_mat[, j]
    if (sum(y_obs) <= 0) next
    y_corr <- tryCatch(as.numeric(base::forwardsolve(C_mat, y_obs)), error = function(e) y_obs)
    y_corr[!is.finite(y_corr) | y_corr < 0] <- 0.0
    s_tot <- sum(y_corr)
    if (s_tot <= 0) next
    m_frac <- y_corr / s_tot
    corr_mid[, j] <- m_frac
    fc_vec[[j]] <- sum((0:N_atoms) * m_frac) / N_atoms
    lbl_vec[[j]] <- 1.0 - m_frac[[1L]]
  }

  # Store MID long-format rows
  for (k_i in 0:N_atoms) {
    mc_mid <- safe_mean(corr_mid[k_i + 1L, grp_vec == case_lvl])
    mr_mid <- safe_mean(corr_mid[k_i + 1L, grp_vec == ctrl_lvl])
    mid_rows[[length(mid_rows) + 1L]] <- data.frame(
      metabolite = mb,
      n_atoms = N_atoms,
      isotopologue = paste0("M+", k_i),
      shift = k_i,
      mean_control = round(mr_mid, 5),
      mean_case = round(mc_mid, 5),
      delta_mid = round(mc_mid - mr_mid, 5),
      stringsAsFactors = FALSE
    )
  }

  # Store per-sample FC rows
  fc_rows[[length(fc_rows) + 1L]] <- data.frame(
    metabolite = mb,
    n_atoms = N_atoms,
    sample = shared,
    condition = grp_vec,
    fractional_contribution = round(fc_vec, 5),
    labeled_fraction = round(lbl_vec, 5),
    stringsAsFactors = FALSE
  )

  # Compare FC between case and control (Welch t-test with zero-variance guard)
  fc_c <- fc_vec[grp_vec == case_lvl]
  fc_r <- fc_vec[grp_vec == ctrl_lvl]
  fc_c <- fc_c[is.finite(fc_c)]
  fc_r <- fc_r[is.finite(fc_r)]
  if (length(fc_c) >= 2L && length(fc_r) >= 2L) {
    mc <- mean(fc_c); mr <- mean(fc_r)
    dfc <- mc - mr
    if (stats::sd(fc_c) <= 1e-12 && stats::sd(fc_r) <= 1e-12) {
      if (abs(dfc) <= 1e-12) {
        tv <- 0.0; pv <- 1.0
      } else {
        wt <- tryCatch(suppressWarnings(stats::wilcox.test(fc_c, fc_r, exact = FALSE)), error = function(e) NULL)
        tv <- NA_real_
        pv <- if (!is.null(wt) && is.finite(wt$p.value)) wt$p.value else NA_real_
        warnings_list <- c(warnings_list,
          paste0("Metabolite '", mb, "': zero within-group FC variance; fell back to Wilcoxon rank-sum p-value."))
      }
    } else {
      tt <- tryCatch(stats::t.test(fc_c, fc_r, var.equal = FALSE), error = function(e) NULL)
      pv <- if (!is.null(tt) && is.finite(tt$p.value)) tt$p.value else NA_real_
      tv <- if (!is.null(tt) && is.finite(tt$statistic)) unname(as.numeric(tt$statistic)) else NA_real_
    }
    m0_c <- mean(corr_mid[1L, grp_vec == case_lvl], na.rm = TRUE)
    m0_r <- mean(corr_mid[1L, grp_vec == ctrl_lvl], na.rm = TRUE)
    diff_rows[[length(diff_rows) + 1L]] <- data.frame(
      metabolite = mb,
      n_atoms = N_atoms,
      fc_control = round(mr, 4),
      fc_case = round(mc, 4),
      delta_fc = round(dfc, 4),
      labeled_frac_control = round(1.0 - m0_r, 4),
      labeled_frac_case = round(1.0 - m0_c, 4),
      t_stat = round(tv, 4),
      pvalue = pv,
      stringsAsFactors = FALSE
    )
  }
}

if (length(diff_rows) == 0L) fail("No metabolites had >= 2 valid replicates per condition with N >= 1 atoms.")

mid_df <- do.call(rbind, mid_rows)
fc_df <- do.call(rbind, fc_rows)
diff_df <- do.call(rbind, diff_rows)
diff_df$fdr <- bh_fdr(diff_df$pvalue)
diff_df$direction <- ifelse(
  is.finite(diff_df$fdr) & diff_df$fdr < opts$fdr & abs(diff_df$delta_fc) >= 0.02,
  ifelse(diff_df$delta_fc > 0, "Increased Labeling", "Decreased Labeling"),
  "Unchanged"
)
diff_df <- diff_df[order(diff_df$fdr, -abs(diff_df$delta_fc)), ]
rownames(diff_df) <- NULL

mid_tsv <- file.path(opts$output_dir, "mid_corrected.tsv")
fc_tsv <- file.path(opts$output_dir, "fractional_contribution.tsv")
diff_tsv <- file.path(opts$output_dir, "isotope_diff_results.tsv")
write_tsv_utf8(mid_df, mid_tsv)
write_tsv_utf8(fc_df, fc_tsv)
write_tsv_utf8(diff_df, diff_tsv)

# --- 2-panel publication-grade figure ---
pal_dir <- c("Increased Labeling" = "#cc503e", "Decreased Labeling" = "#1d6996", "Unchanged" = "#94a3b8")
top_fc <- head(diff_df, 15L)
top_fc$metabolite <- factor(top_fc$metabolite, levels = rev(top_fc$metabolite))

p_fc <- ggplot(top_fc, aes(x = delta_fc, y = metabolite, fill = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_col(width = 0.68, color = "#1e293b", linewidth = 0.3) +
  scale_fill_manual(values = pal_dir) +
  labs(
    title = paste0("A. ", tracer_val, " Fractional Contribution Shift (", case_lvl, " vs ", ctrl_lvl, ")"),
    subtitle = sprintf("n=%d metabolites | Increased=%d, Decreased=%d (FDR<%.2g, nat. corr.=%s)",
                       nrow(diff_df), sum(diff_df$direction == "Increased Labeling"),
                       sum(diff_df$direction == "Decreased Labeling"), opts$fdr,
                       if (isTRUE(opts$correct_natural)) "ON" else "OFF"),
    x = "Delta Fractional Contribution (Case - Control)",
    y = NULL,
    fill = "Flux Shift"
  ) +
  theme_phi(base_size = 9.5)

# Panel B: Stacked MID bars for top 6 metabolites across Control vs Case
top6_mb <- head(diff_df$metabolite, 6L)
sub_mid <- mid_df[mid_df$metabolite %in% top6_mb, , drop = FALSE]
sub_long <- rbind(
  data.frame(metabolite = sub_mid$metabolite, isotopologue = sub_mid$isotopologue, shift = sub_mid$shift,
             condition = ctrl_lvl, fraction = sub_mid$mean_control, stringsAsFactors = FALSE),
  data.frame(metabolite = sub_mid$metabolite, isotopologue = sub_mid$isotopologue, shift = sub_mid$shift,
             condition = case_lvl, fraction = sub_mid$mean_case, stringsAsFactors = FALSE)
)
sub_long <- sub_long[is.finite(sub_long$fraction), , drop = FALSE]
sub_long$metabolite <- factor(sub_long$metabolite, levels = top6_mb)
sub_long$condition <- factor(sub_long$condition, levels = c(ctrl_lvl, case_lvl))
iso_lvls <- paste0("M+", sort(unique(sub_long$shift)))
sub_long$isotopologue <- factor(sub_long$isotopologue, levels = iso_lvls)

p_mid <- ggplot(sub_long, aes(x = condition, y = fraction, fill = isotopologue)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.25) +
  facet_wrap(~ metabolite, ncol = 3L) +
  scale_y_continuous(limits = c(0, 1.02)) +
  labs(
    title = paste0("B. Corrected ", tracer_val, " Mass Isotopomer Distributions (Top 6)"),
    x = NULL,
    y = "Corrected Isotopologue Fraction (MID)",
    fill = "Isotopologue"
  ) +
  theme_phi(base_size = 9)

fig_png <- file.path(opts$output_dir, "isotope_tracing_overview.png")
fig_list <- list(overview = fig_png)
if (requireNamespace("patchwork", quietly = TRUE)) {
  comb_p <- patchwork::wrap_plots(p_fc, p_mid, widths = c(1.0, 1.2))
  save_ggplot(comb_p, fig_png, width = 13.0, height = 5.8, dpi = 300)
} else {
  save_ggplot(p_fc, fig_png, width = 7.6, height = 5.4, dpi = 300)
  fig_mid <- file.path(opts$output_dir, "isotope_mid_profiles.png")
  save_ggplot(p_mid, fig_mid, width = 8.4, height = 5.8, dpi = 300)
  write_artifact(fig_mid, tool = "mb_isotope_tracing.R", title = "Corrected MID Profiles", inputs = c(opts$input, opts$metadata))
  fig_list$mid_profiles <- fig_mid
}

write_artifact(mid_tsv, tool = "mb_isotope_tracing.R", title = "Corrected Mass Isotopomer Distributions", inputs = c(opts$input, opts$metadata))
write_artifact(fc_tsv, tool = "mb_isotope_tracing.R", title = "Per-Sample Fractional Contribution", inputs = c(opts$input, opts$metadata))
write_artifact(diff_tsv, tool = "mb_isotope_tracing.R", title = "Differential Isotope Labeling Results", inputs = c(opts$input, opts$metadata))
write_artifact(fig_png, tool = "mb_isotope_tracing.R", title = "Isotope Tracing Overview Plot", inputs = c(opts$input, opts$metadata))

emit(list(
  tool = "mb_isotope_tracing.R",
  input = opts$input,
  metadata = opts$metadata,
  tracer = tracer_val,
  natural_abundance = p_nat,
  correct_natural = isTRUE(opts$correct_natural),
  case = case_lvl,
  control = ctrl_lvl,
  n_samples = length(shared),
  n_metabolites = nrow(diff_df),
  n_increased = sum(diff_df$direction == "Increased Labeling"),
  n_decreased = sum(diff_df$direction == "Decreased Labeling"),
  top_hits = head(diff_df[diff_df$direction != "Unchanged", , drop = FALSE], 15L),
  warnings = as.list(warnings_list),
  tables = list(
    mid_corrected = mid_tsv,
    fractional_contribution = fc_tsv,
    diff_results = diff_tsv
  ),
  figures = fig_list
))
