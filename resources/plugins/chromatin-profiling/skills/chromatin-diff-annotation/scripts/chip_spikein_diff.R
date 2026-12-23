#!/usr/bin/env Rscript
# chip_spikein_diff.R — Exogenous Spike-In Normalized Differential Chromatin Binding
# (ChIP-Rx / CUT&RUN / CUT&Tag) with TMM-vs-Spike-In Global Epigenomic Shift Audit.
#
# Methodological References:
#   1. Orlando DA, Chen MW, Brown VE, Solanki S, Choi YJ, Olson ER, Fritz CC,
#      Bradner JE, Guenther MG. "Quantitative ChIP-Seq Normalization Reveals Global
#      Modulation of the Epigenome." Cell Reports 9(3):1163-1170 (2014).
#      doi:10.1016/j.celrep.2014.10.018.
#      -> ChIP-Rx exogenous spike-in reference scaling (eff_lib proportional to N_spike)
#         to recover global histone-mark gains/losses hidden by library-size normalization.
#   2. Meers MP, Bryson TD, Henikoff JG, Henikoff S. "Improved CUT&RUN chromatin
#      profiling tools." eLife 8:e46314 (2019). doi:10.7554/eLife.46314.
#      -> Heterologous E. coli / Drosophila spike-in calibration for CUT&RUN/CUT&Tag.
#   3. Lun ATL, Smyth GK. "csaw: a Bioconductor package for differential binding
#      analysis of ChIP-seq data using sliding windows." Nucleic Acids Research
#      44(5):e45 (2016). doi:10.1093/nar/gkv1191.
#      -> edgeR quasi-likelihood negative binomial GLM with custom log-offsets.

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(f) == 0L) return(getwd())
  normalizePath(dirname(f[[1L]]), winslash = "/", mustWork = FALSE)
}
.sd <- .get_script_dir()
.common_candidates <- c(
  file.path(.sd, "..", "..", "..", "lib", "_common.R"),
  file.path(.sd, "_common.R")
)
.common_path <- .common_candidates[file.exists(.common_candidates)][1L]
if (is.na(.common_path)) stop("Cannot locate _common.R", call. = FALSE)
source(.common_path, local = FALSE)

init_chip_runtime()
need("edgeR", "ggplot2", "ggrepel")
suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
})

flags <- parse_flags()
counts_path <- flag_req(flags, "counts")
metadata_path <- flag_req(flags, "metadata")
output_dir <- flag_str(flags, "output_dir", "results/spikein_diff")
sample_col <- flag_str(flags, "sample_col", "sample")
group_col <- flag_str(flags, "group_col", "condition")
spikein_col <- flag_str(flags, "spikein_col", "spikein_reads")
spikein_mode <- tolower(flag_str(flags, "spikein_mode", "reads"))
case_lvl <- flag_str(flags, "case")
ctrl_lvl <- flag_str(flags, "control")
covariates_arg <- flag_str(flags, "covariates")
gc_col <- flag_str(flags, "gc_col")
min_count <- flag_num(flags, "min_count", 10.0)
fdr_cutoff <- flag_num(flags, "fdr", 0.05)
lfc_cutoff <- flag_num(flags, "lfc", 0.5)

if (!(spikein_mode %in% c("reads", "scale_factor"))) {
  fail("--spikein_mode must be 'reads' (raw exogenous spike-in read counts) or 'scale_factor' (precomputed ChIP-Rx rx factor).")
}
if (!is.finite(fdr_cutoff) || fdr_cutoff <= 0 || fdr_cutoff > 1) fail("--fdr must be in (0, 1].")
if (!is.finite(lfc_cutoff) || lfc_cutoff < 0) fail("--lfc must be >= 0.")
if (!is.finite(min_count) || min_count < 0) fail("--min_count must be >= 0.")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_delim_safe <- function(path) {
  if (!file.exists(path)) fail(paste0("File not found: ", path))
  first <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (length(first) && grepl("\t", first, fixed = TRUE)) "\t" else ","
  utils::read.table(path, header = TRUE, sep = sep, quote = "\"", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE)
}

read_metadata_safe <- function(path) {
  if (!file.exists(path)) fail(paste0("File not found: ", path))
  first <- readLines(path, n = 1L, warn = FALSE)
  if (length(first) == 0L) fail(paste0("Metadata file is empty: ", path))
  sep <- if (grepl("\t", first[[1L]], fixed = TRUE)) "\t" else ","
  fields <- trimws(strsplit(first[[1L]], sep, fixed = TRUE)[[1L]])
  # Auto-detect headerless 3-column nf-core/cutandrun scale-factors.csv (sample_id,group,scale_factor)
  if (length(fields) == 3L) {
    val3 <- suppressWarnings(as.numeric(fields[[3L]]))
    if (is.finite(val3) && val3 > 0) {
      df <- utils::read.table(path, header = FALSE, sep = sep, quote = "\"", comment.char = "",
                              check.names = FALSE, stringsAsFactors = FALSE)
      colnames(df) <- c("sample", "condition", "scale_factor")
      info("detected headerless 3-column nf-core/cutandrun scale-factors table: ", path)
      return(df)
    }
  }
  utils::read.table(path, header = TRUE, sep = sep, quote = "\"", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE)
}

cnt_df <- read_delim_safe(counts_path)
meta_df <- read_metadata_safe(metadata_path)
if (identical(spikein_mode, "scale_factor") && !(spikein_col %in% colnames(meta_df)) && ("scale_factor" %in% colnames(meta_df))) {
  spikein_col <- "scale_factor"
}

if (ncol(cnt_df) < 3L) fail("--counts table must have peak ID column plus >= 2 sample columns.")
if (!(sample_col %in% colnames(meta_df))) fail(paste0("sample_col not found in metadata: ", sample_col))
if (!(group_col %in% colnames(meta_df))) fail(paste0("group_col not found in metadata: ", group_col))
if (!(spikein_col %in% colnames(meta_df))) fail(paste0("spikein_col not found in metadata: ", spikein_col))

peak_col <- colnames(cnt_df)[[1L]]
peak_ids <- make.unique(trimws(as.character(cnt_df[[peak_col]])))

warnings_list <- character(0)
meta_df[[sample_col]] <- trimws(as.character(meta_df[[sample_col]]))
if (any(duplicated(meta_df[[sample_col]]))) {
  warnings_list <- c(warnings_list, "Duplicate sample IDs in metadata; retained first occurrence.")
  meta_df <- meta_df[!duplicated(meta_df[[sample_col]]), , drop = FALSE]
}

meta_df[[group_col]] <- trimws(as.character(meta_df[[group_col]]))
valid_g <- !is.na(meta_df[[group_col]]) & nzchar(meta_df[[group_col]]) &
  !(tolower(meta_df[[group_col]]) %in% c("na", "nan", "null"))
meta_df <- meta_df[valid_g, , drop = FALSE]

non_sample_cols <- c(peak_col)
if (!is.null(gc_col) && nzchar(gc_col) && gc_col %in% colnames(cnt_df)) {
  non_sample_cols <- c(non_sample_cols, gc_col)
}
# Filter metadata to samples present in the counts table BEFORE inferring control/case levels
# (prevents IgG control rows in nf-core/cutandrun scale-factors.csv from hijacking auto-level selection)
shared_all <- intersect(meta_df[[sample_col]], setdiff(colnames(cnt_df), non_sample_cols))
if (length(shared_all) < 4L) fail("Need >= 4 shared samples (>= 2 per condition) between counts and metadata.")
meta_df <- meta_df[match(shared_all, meta_df[[sample_col]]), , drop = FALSE]

levels_avail <- sort(unique(meta_df[[group_col]]))
if (length(levels_avail) < 2L) fail("group_col must contain at least 2 distinct levels among samples present in counts.")
if (is.null(ctrl_lvl) || !nzchar(ctrl_lvl)) ctrl_lvl <- levels_avail[[1L]]
if (is.null(case_lvl) || !nzchar(case_lvl)) {
  rem <- setdiff(levels_avail, ctrl_lvl)
  if (length(rem) == 0L) fail("Could not resolve distinct --case level.")
  case_lvl <- rem[[1L]]
}
if (identical(ctrl_lvl, case_lvl)) fail("--case and --control must be distinct.")
if (!(ctrl_lvl %in% levels_avail)) fail(paste0("--control not found in group_col among counted samples: ", ctrl_lvl))
if (!(case_lvl %in% levels_avail)) fail(paste0("--case not found in group_col among counted samples: ", case_lvl))

meta_df <- meta_df[meta_df[[group_col]] %in% c(ctrl_lvl, case_lvl), , drop = FALSE]
shared <- meta_df[[sample_col]]
if (length(shared) < 4L) fail("Need >= 4 shared samples (>= 2 per condition) between counts and metadata.")
grp_vec <- meta_df[[group_col]]
n_case <- sum(grp_vec == case_lvl)
n_ctrl <- sum(grp_vec == ctrl_lvl)
if (n_case < 2L || n_ctrl < 2L) {
  fail(paste0("Need >= 2 replicates per condition; found ", n_case, " '", case_lvl, "' and ", n_ctrl, " '", ctrl_lvl, "'."))
}

spike_raw <- suppressWarnings(as.numeric(as.character(meta_df[[spikein_col]])))
if (any(!is.finite(spike_raw) | spike_raw <= 0)) {
  fail(paste0("All values in --spikein_col ('", spikein_col, "') must be finite positive numbers."))
}

mat <- matrix(
  suppressWarnings(as.numeric(as.matrix(cnt_df[, shared, drop = FALSE]))),
  nrow = nrow(cnt_df),
  ncol = length(shared),
  dimnames = list(peak_ids, shared)
)
mat[!is.finite(mat) | mat < 0] <- 0.0
mat <- round(mat)

# Filter low-count peaks
keep_peaks <- rowSums(mat >= min_count) >= 2L
if (sum(keep_peaks) < 2L) {
  keep_peaks <- rowSums(mat) > 0
  warnings_list <- c(warnings_list, paste0("Relaxed --min_count (", min_count, ") filter because <2 peaks passed."))
}
if (sum(keep_peaks) < 2L) fail("Fewer than 2 non-zero peaks remain after filtering.")
mat <- mat[keep_peaks, , drop = FALSE]
gc_vec <- NULL
if (!is.null(gc_col) && nzchar(gc_col)) {
  if (gc_col %in% colnames(cnt_df)) {
    gc_vec <- suppressWarnings(as.numeric(cnt_df[[gc_col]][keep_peaks]))
  } else {
    warnings_list <- c(warnings_list, paste0("--gc_col '", gc_col, "' not found in counts table; skipping GC-bias diagnostic."))
  }
}

# Build full-rank design matrix with optional covariates (backtick-safe, collinearity-guarded)
bt_quote <- function(nm) paste0("`", gsub("`", "", nm, fixed = TRUE), "`")
design_df <- data.frame(.grp = factor(grp_vec, levels = c(ctrl_lvl, case_lvl)), stringsAsFactors = FALSE)
base_design <- stats::model.matrix(~ .grp, data = design_df)
kept_covs <- character(0)
if (!is.null(covariates_arg) && nzchar(covariates_arg)) {
  covs_req <- trimws(unlist(strsplit(covariates_arg, ",", fixed = TRUE)))
  covs_req <- covs_req[nzchar(covs_req)]
  missing_covs <- setdiff(covs_req, colnames(meta_df))
  if (length(missing_covs) > 0L) {
    warnings_list <- c(warnings_list, paste0("Covariate(s) not found in metadata: ", paste(missing_covs, collapse = ", ")))
  }
  covs <- setdiff(covs_req[covs_req %in% colnames(meta_df)], c(sample_col, group_col, spikein_col))
  cur_design <- base_design
  for (cv in covs) {
    vc <- trimws(as.character(meta_df[[cv]]))
    vc[!nzchar(vc) | tolower(vc) %in% c("na", "nan", "null")] <- NA_character_
    if (any(is.na(vc))) {
      warnings_list <- c(warnings_list, paste0("Skipped covariate '", cv, "' due to missing values."))
      next
    }
    nv <- suppressWarnings(as.numeric(vc))
    cand_val <- if (all(is.finite(nv)) && length(unique(nv)) > 1L) {
      nv
    } else {
      fv <- factor(vc)
      if (nlevels(fv) >= 2L) fv else NULL
    }
    if (is.null(cand_val)) {
      warnings_list <- c(warnings_list, paste0("Skipped constant covariate '", cv, "'."))
      next
    }
    test_df <- design_df
    test_df[[cv]] <- cand_val
    test_rhs <- c(".grp", vapply(c(kept_covs, cv), bt_quote, character(1L)))
    test_design <- stats::model.matrix(stats::as.formula(paste("~", paste(test_rhs, collapse = " + "))), data = test_df)
    if (ncol(test_design) >= nrow(test_design)) {
      warnings_list <- c(warnings_list, paste0("Skipped covariate '", cv, "' due to insufficient residual degrees of freedom."))
      next
    }
    if (qr(test_design)$rank < ncol(test_design)) {
      warnings_list <- c(warnings_list, paste0("Skipped collinear/rank-deficient covariate '", cv, "'."))
      next
    }
    design_df[[cv]] <- cand_val
    kept_covs <- c(kept_covs, cv)
    cur_design <- test_design
  }
  design <- cur_design
} else {
  design <- base_design
}
if (ncol(design) >= nrow(design) || qr(design)$rank < ncol(design)) {
  fail("Design matrix is rank-deficient or has zero residual degrees of freedom.")
}

# --- ChIP-Rx Spike-In effective library size calibration ---
# Orlando et al. (Cell Reports 2014): true endogenous abundance is proportional to
# raw_count / N_spike_i (or raw_count * rx_factor_i when spikein_mode == "scale_factor").
# In edgeR NB GLM, log(mu_gi) = x_i^T beta_g + offset_i, so offset_i = log(eff_lib_i)
# with eff_lib_i proportional to N_spike_i (reads mode) or 1 / rx_factor_i (scale_factor mode).
lib_sizes <- colSums(mat)
if (any(lib_sizes <= 0)) fail("One or more samples have zero total peak counts.")

rel_eff_lib <- if (spikein_mode == "reads") {
  spike_raw / exp(mean(log(spike_raw)))
} else {
  inv_sf <- 1.0 / spike_raw
  inv_sf / exp(mean(log(inv_sf)))
}
eff_lib_spike <- exp(mean(log(lib_sizes))) * rel_eff_lib
rx_multiplier <- 1.0 / rel_eff_lib

# 1. Spike-In Normalized edgeR QL GLM
y_sp <- edgeR::DGEList(counts = mat)
y_sp$offset <- matrix(log(eff_lib_spike), nrow = nrow(mat), ncol = ncol(mat), byrow = TRUE)
y_sp <- edgeR::estimateDisp(y_sp, design)
fit_sp <- edgeR::glmQLFit(y_sp, design, robust = TRUE)
qlf_sp <- edgeR::glmQLFTest(fit_sp, coef = 2L)
tab_sp <- qlf_sp$table
tab_sp$fdr <- stats::p.adjust(tab_sp$PValue, method = "BH")

# 2. Standard TMM Normalized edgeR QL GLM (side-by-side comparison to expose global shift)
y_tmm <- edgeR::DGEList(counts = mat)
y_tmm <- edgeR::calcNormFactors(y_tmm, method = "TMM")
y_tmm <- edgeR::estimateDisp(y_tmm, design)
fit_tmm <- edgeR::glmQLFit(y_tmm, design, robust = TRUE)
qlf_tmm <- edgeR::glmQLFTest(fit_tmm, coef = 2L)
tab_tmm <- qlf_tmm$table
tab_tmm$fdr <- stats::p.adjust(tab_tmm$PValue, method = "BH")

res_df <- data.frame(
  peak = rownames(mat),
  logCPM = round(tab_sp$logCPM, 4),
  logFC_spikein = round(tab_sp$logFC, 4),
  pvalue_spikein = tab_sp$PValue,
  fdr_spikein = tab_sp$fdr,
  logFC_tmm = round(tab_tmm$logFC, 4),
  pvalue_tmm = tab_tmm$PValue,
  fdr_tmm = tab_tmm$fdr,
  lfc_shift = round(tab_sp$logFC - tab_tmm$logFC, 4),
  stringsAsFactors = FALSE
)
if (!is.null(gc_vec)) res_df$gc_content <- round(gc_vec, 4)

res_df$status_spikein <- ifelse(
  is.finite(res_df$fdr_spikein) & res_df$fdr_spikein < fdr_cutoff & abs(res_df$logFC_spikein) >= lfc_cutoff,
  ifelse(res_df$logFC_spikein > 0, "Gained", "Lost"),
  "Unchanged"
)
res_df$status_tmm <- ifelse(
  is.finite(res_df$fdr_tmm) & res_df$fdr_tmm < fdr_cutoff & abs(res_df$logFC_tmm) >= lfc_cutoff,
  ifelse(res_df$logFC_tmm > 0, "Gained", "Lost"),
  "Unchanged"
)
res_df$sign_flipped_by_tmm <- (res_df$status_spikein != "Unchanged") &
  (res_df$status_tmm != "Unchanged") &
  (res_df$status_spikein != res_df$status_tmm)

res_df <- res_df[order(res_df$fdr_spikein, -abs(res_df$logFC_spikein)), ]
rownames(res_df) <- NULL

global_lfc_shift <- stats::median(res_df$logFC_spikein - res_df$logFC_tmm, na.rm = TRUE)
n_gained_sp <- sum(res_df$status_spikein == "Gained")
n_lost_sp <- sum(res_df$status_spikein == "Lost")
n_gained_tmm <- sum(res_df$status_tmm == "Gained")
n_lost_tmm <- sum(res_df$status_tmm == "Lost")
n_sign_flipped <- sum(res_df$sign_flipped_by_tmm)
n_rescued <- sum(res_df$status_spikein != "Unchanged" & res_df$status_tmm == "Unchanged")
n_false_pos_tmm <- sum(res_df$status_spikein == "Unchanged" & res_df$status_tmm != "Unchanged")

# Optional GC-bias correlation diagnostic
gc_cor_sp <- NA_real_
if (!is.null(gc_vec) && sum(is.finite(gc_vec)) >= 10L && stats::sd(gc_vec, na.rm = TRUE) > 1e-8) {
  gc_cor_sp <- round(stats::cor(res_df$gc_content, res_df$logFC_spikein, use = "complete.obs"), 4)
  if (is.finite(gc_cor_sp) && abs(gc_cor_sp) >= 0.3) {
    warnings_list <- c(warnings_list,
      paste0("Substantial GC-content correlation with spike-in logFC detected (r=", gc_cor_sp, "); verify CUT&Tag/ChIP-seq GC bias."))
  }
}

# Sample-level scaling summary table
sf_df <- data.frame(
  sample = shared,
  condition = grp_vec,
  endogenous_counts = as.numeric(round(lib_sizes)),
  spikein_input = spike_raw,
  spikein_eff_lib = round(eff_lib_spike, 1),
  chip_rx_multiplier = round(rx_multiplier, 4),
  tmm_norm_factor = round(y_tmm$samples$norm.factors, 4),
  stringsAsFactors = FALSE
)

res_tsv <- file.path(output_dir, "spikein_diff_results.tsv")
sf_tsv <- file.path(output_dir, "spikein_scaling_factors.tsv")
utils::write.table(res_df, file = res_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(sf_df, file = sf_tsv, sep = "\t", row.names = FALSE, quote = FALSE)

# --- Publication-grade 2-panel figure ---
pal_st <- c("Gained" = "#cc503e", "Lost" = "#1d6996", "Unchanged" = "#cbd5e1")

p_comp <- ggplot(res_df, aes(x = logFC_tmm, y = logFC_spikein, color = status_spikein)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "#94a3b8", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#94a3b8", linewidth = 0.35) +
  geom_point(alpha = 0.72, size = 1.6) +
  scale_color_manual(values = pal_st) +
  labs(
    title = "A. Spike-In vs Standard TMM log2FC",
    subtitle = sprintf("Global shift = %+.2f log2FC | Rescued=%d | TMM sign-flipped=%d",
                       global_lfc_shift, n_rescued, n_sign_flipped),
    x = "Standard TMM log2FC (Assumes Constant Global Signal)",
    y = "ChIP-Rx Spike-In log2FC",
    color = "Spike-In Status"
  ) +
  theme_bw(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

plot_v <- res_df
plot_v$neglog10_fdr <- -log10(pmax(plot_v$fdr_spikein, 1e-300))
lbl_v <- head(plot_v[plot_v$status_spikein != "Unchanged", , drop = FALSE], 10L)

p_vol <- ggplot(plot_v, aes(x = logFC_spikein, y = neglog10_fdr, color = status_spikein)) +
  geom_point(alpha = 0.75, size = 1.6) +
  geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "#475569", linewidth = 0.5) +
  scale_color_manual(values = pal_st) +
  labs(
    title = paste0("B. Spike-In Differential Binding (", case_lvl, " vs ", ctrl_lvl, ")"),
    subtitle = sprintf("Gained=%d, Lost=%d (TMM: Gained=%d, Lost=%d) | FDR<%.2g",
                       n_gained_sp, n_lost_sp, n_gained_tmm, n_lost_tmm, fdr_cutoff),
    x = "Spike-In Normalized log2FC",
    y = "-log10(BH FDR)",
    color = "Spike-In Status"
  ) +
  theme_bw(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
if (nrow(lbl_v) > 0L) {
  p_vol <- p_vol + ggrepel::geom_text_repel(data = lbl_v, aes(label = peak), size = 2.6, max.overlaps = 12, show.legend = FALSE)
}

fig_png <- file.path(output_dir, "spikein_diff_overview.png")
fig_list <- list(overview = fig_png)
if (requireNamespace("patchwork", quietly = TRUE)) {
  comb_p <- patchwork::wrap_plots(p_comp, p_vol, guides = "collect")
  ggplot2::ggsave(fig_png, comb_p, width = 12.2, height = 5.4, dpi = 300, bg = "white")
} else {
  ggplot2::ggsave(fig_png, p_comp, width = 7.6, height = 5.4, dpi = 300, bg = "white")
  fig_vol <- file.path(output_dir, "spikein_diff_volcano.png")
  ggplot2::ggsave(fig_vol, p_vol, width = 7.6, height = 5.4, dpi = 300, bg = "white")
  fig_list$volcano <- fig_vol
}

emit(list(
  tool = "chip_spikein_diff.R",
  counts = counts_path,
  metadata = metadata_path,
  case = case_lvl,
  control = ctrl_lvl,
  spikein_col = spikein_col,
  spikein_mode = spikein_mode,
  n_samples = length(shared),
  n_case = n_case,
  n_control = n_ctrl,
  n_peaks_tested = nrow(res_df),
  global_lfc_shift = round(global_lfc_shift, 4),
  n_gained_spikein = n_gained_sp,
  n_lost_spikein = n_lost_sp,
  n_gained_tmm = n_gained_tmm,
  n_lost_tmm = n_lost_tmm,
  n_rescued_by_spikein = n_rescued,
  n_false_positives_by_tmm = n_false_pos_tmm,
  n_sign_flipped_by_tmm = n_sign_flipped,
  gc_lfc_correlation = gc_cor_sp,
  top_peaks = head(res_df[res_df$status_spikein != "Unchanged", , drop = FALSE], 15L),
  warnings = as.list(warnings_list),
  tables = list(diff_results = res_tsv, scaling_factors = sf_tsv),
  figures = fig_list
))
