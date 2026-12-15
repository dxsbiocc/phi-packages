#!/usr/bin/env Rscript
# prot_tpp_stability.R — Thermal Proteome Profiling (TPP / CETSA) NPARC melting-curve
# target deconvolution and Proteome Integral Solubility Alteration (PISA) analysis.
#
# Methodological References:
#   1. Savitski MM, Reinhard FBM, Franken H, et al. "Tracking cancer drugs in
#      living cells by thermal profiling of the proteome." Science 346:1255784 (2014).
#      doi:10.1126/science.1255784.
#      -> 4-parameter sigmoid thermal denaturation curve & melting point shift (delta Tm).
#   2. Childs D, Bach K, Franken H, Anders S, Kurzawa N, Bantscheff M, Savitski MM,
#      Huber W. "Nonparametric Analysis of Thermal Proteome Profiles Reveals Novel
#      Drug-Binding Proteins (NPARC)." Molecular & Cellular Proteomics 18(12):2506-2515 (2019).
#      doi:10.1074/mcp.TIR119.001481.
#      -> Nested null vs alternative sigmoid curve fitting, empirical-Bayes pooled
#         variance s0^2 and effective degrees of freedom (d1, d2) F-test + BH FDR.
#   3. Gaetani M, Sabatier P, Saei AA, Beusch CM, Yang Z, Lundstrom SL, Zubarev RA.
#      "Proteome Integral Solubility Alteration: A High-Throughput Proteomics Assay
#      for Target Deconvolution." Journal of Proteome Research 18(11):4027-4037 (2019).
#      doi:10.1021/acs.jproteome.9b00500.
#      -> Pooled-temperature integral solubility shift (delta Sm) moderated t-test.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")
require_pkg("ggrepel")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Protein x sample thermal/solubility matrix TSV/CSV (relative fold-change or log2 intensity)"),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE,
       help = "Sample metadata TSV/CSV (sample, condition, and temperature for mode=tpp)"),
  list(flag = "--mode", dest = "mode", type = "character", default = "tpp",
       help = "Assay design: tpp (NPARC melting curves) or pisa (pooled-temperature soluble integral)"),
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL,
       help = "Optional protein/gene identifier column (auto-detected if omitted)"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition",
       help = "Condition column in metadata (default condition)"),
  list(flag = "--temp_col", dest = "temp_col", type = "character", default = "temperature",
       help = "Temperature column (Celsius) in metadata for mode=tpp (default temperature)"),
  list(flag = "--case", dest = "case", type = "character", required = TRUE,
       help = "Drug / ligand treatment condition label"),
  list(flag = "--control", dest = "control", type = "character", required = TRUE,
       help = "Vehicle / DMSO control condition label"),
  list(flag = "--min_temps", dest = "min_temps", type = "integer", default = 6L,
       help = "Minimum distinct temperatures per condition for curve fitting in mode=tpp (default 6)"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05,
       help = "BH FDR cutoff for significant thermal-shift targets (default 0.05)"),
  list(flag = "--min_delta_tm", dest = "min_delta_tm", type = "double", default = 1.0,
       help = "Minimum |delta Tm| (C) in mode=tpp or |delta Sm| (log2FC) in mode=pisa (default 1.0)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for tables and overview PNG")
), description = "TPP (NPARC melting curves) and PISA thermal stability target deconvolution")

mode_val <- tolower(trimws(opts$mode))
if (!(mode_val %in% c("tpp", "pisa"))) fail("--mode must be 'tpp' or 'pisa'.")
if (identical(opts$case, opts$control)) fail("--case and --control must be distinct.")
if (!is.finite(opts$fdr) || opts$fdr <= 0 || opts$fdr > 1) fail("--fdr must be in (0, 1].")
if (!is.finite(opts$min_delta_tm) || opts$min_delta_tm < 0) fail("--min_delta_tm must be >= 0.")
if (!is.finite(opts$min_temps) || opts$min_temps < 4L) fail("--min_temps must be >= 4.")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# Load protein matrix & metadata
df_in <- read_table(opts$input)
meta <- read_table(opts$metadata)
scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
if (!(scol %in% colnames(meta))) fail(paste0("sample_col not found in metadata: ", scol))
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col not found in metadata: ", opts$group_col))

id_col <- if (!is.null(opts$id_col) && nzchar(opts$id_col)) opts$id_col else colnames(df_in)[[1L]]
if (!(id_col %in% colnames(df_in))) fail(paste0("id_col not found in input: ", id_col))

meta[[scol]] <- trimws(as.character(meta[[scol]]))
meta[[opts$group_col]] <- trimws(as.character(meta[[opts$group_col]]))
meta <- meta[meta[[opts$group_col]] %in% c(opts$case, opts$control), , drop = FALSE]
if (nrow(meta) == 0L) fail("No metadata rows matched --case or --control.")

warnings_list <- character(0)
if (any(duplicated(meta[[scol]]))) {
  warnings_list <- c(warnings_list, "Duplicate sample IDs detected in metadata; retained first occurrence per sample.")
}
shared <- intersect(meta[[scol]], setdiff(colnames(df_in), id_col))
if (length(shared) < 4L) fail("Need >= 4 shared samples between input matrix and metadata.")
meta <- meta[match(shared, meta[[scol]]), , drop = FALSE]

prot_ids <- make.unique(trimws(as.character(df_in[[id_col]])))
mat <- matrix(
  suppressWarnings(as.numeric(as.matrix(df_in[, shared, drop = FALSE]))),
  nrow = nrow(df_in),
  ncol = length(shared),
  dimnames = list(prot_ids, shared)
)

cond_vec <- meta[[opts$group_col]]

# ==============================================================================
# Mode 1: PISA (Pooled-temperature integral solubility alteration via limma)
# ==============================================================================
if (mode_val == "pisa") {
  require_pkg("limma")
  n_case <- sum(cond_vec == opts$case)
  n_ctrl <- sum(cond_vec == opts$control)
  if (n_case < 2L || n_ctrl < 2L) fail("PISA mode requires >= 2 replicates per condition.")

  # Auto-log2 if linear intensities detected
  sc <- infer_prot_scale(mat)
  if (sc == "raw_intensity") {
    mat[mat <= 0] <- NA_real_
    mat <- log2(mat)
    warnings_list <- c(warnings_list, "Detected linear intensities in PISA matrix; applied log2 transformation.")
  }

  keep_p <- rowSums(is.finite(mat[, cond_vec == opts$case, drop = FALSE])) >= 2L &
    rowSums(is.finite(mat[, cond_vec == opts$control, drop = FALSE])) >= 2L
  mat <- mat[keep_p, , drop = FALSE]
  if (nrow(mat) == 0L) fail("No proteins had >= 2 finite measurements in both conditions.")

  grp_f <- factor(cond_vec, levels = c(opts$control, opts$case))
  design <- stats::model.matrix(~ grp_f)
  fit <- limma::eBayes(limma::lmFit(mat, design))
  tt <- limma::topTable(fit, coef = 2L, number = Inf, sort.by = "none")

  res_df <- data.frame(
    protein = rownames(tt),
    delta_sm = round(tt$logFC, 4),
    mean_expr = round(tt$AveExpr, 4),
    t_stat = round(tt$t, 4),
    pvalue = tt$P.Value,
    fdr = stats::p.adjust(tt$P.Value, method = "BH"),
    stringsAsFactors = FALSE
  )
  res_df$direction <- ifelse(
    is.finite(res_df$fdr) & res_df$fdr < opts$fdr & abs(res_df$delta_sm) >= opts$min_delta_tm,
    ifelse(res_df$delta_sm > 0, "Stabilized", "Destabilized"),
    "Unchanged"
  )
  res_df <- res_df[order(res_df$fdr, -abs(res_df$delta_sm)), ]
  rownames(res_df) <- NULL

  res_tsv <- file.path(opts$output_dir, "tpp_stability_results.tsv")
  write_tsv(res_df, res_tsv)

  plot_df <- res_df
  plot_df$neglog10_fdr <- -log10(pmax(plot_df$fdr, 1e-300))
  pal_dir <- c("Stabilized" = "#cc503e", "Destabilized" = "#1d6996", "Unchanged" = "#cbd5e1")
  lbl_df <- head(plot_df[plot_df$direction != "Unchanged", , drop = FALSE], 12L)

  p_vol <- ggplot(plot_df, aes(x = delta_sm, y = neglog10_fdr, color = direction)) +
    geom_point(alpha = 0.8, size = 1.9) +
    geom_hline(yintercept = -log10(opts$fdr), linetype = "dashed", color = "#475569", linewidth = 0.5) +
    geom_vline(xintercept = c(-opts$min_delta_tm, opts$min_delta_tm), linetype = "dashed", color = "#475569", linewidth = 0.5) +
    scale_color_manual(values = pal_dir) +
    labs(
      title = paste0("PISA Thermal Stability: ", opts$case, " vs ", opts$control),
      subtitle = sprintf("n=%d proteins | Stabilized=%d, Destabilized=%d (FDR<%.2g, |dSm|>=%.2g)",
                         nrow(res_df), sum(res_df$direction == "Stabilized"),
                         sum(res_df$direction == "Destabilized"), opts$fdr, opts$min_delta_tm),
      x = "Integral Solubility Shift (Delta Sm, log2FC)",
      y = "-log10(BH FDR)",
      color = "Status"
    ) +
    theme_phi(base_size = 10)
  if (nrow(lbl_df) > 0L) {
    p_vol <- p_vol + ggrepel::geom_text_repel(data = lbl_df, aes(label = protein), size = 3.0, show.legend = FALSE)
  }

  fig_png <- file.path(opts$output_dir, "tpp_stability_overview.png")
  save_ggplot(p_vol, fig_png, width = 8.0, height = 5.6, dpi = 300)

  write_artifact(res_tsv, tool = "prot_tpp_stability.R", title = "PISA Stability Results", inputs = c(opts$input, opts$metadata))
  write_artifact(fig_png, tool = "prot_tpp_stability.R", title = "PISA Volcano Overview", inputs = c(opts$input, opts$metadata))

  emit(list(
    tool = "prot_tpp_stability.R",
    mode = "pisa",
    input = opts$input,
    metadata = opts$metadata,
    case = opts$case,
    control = opts$control,
    n_proteins_tested = nrow(res_df),
    n_stabilized = sum(res_df$direction == "Stabilized"),
    n_destabilized = sum(res_df$direction == "Destabilized"),
    top_targets = head(res_df[res_df$direction != "Unchanged", , drop = FALSE], 15L),
    warnings = as.list(warnings_list),
    tables = list(stability_results = res_tsv),
    figures = list(overview = fig_png)
  ))
}

# ==============================================================================
# Mode 2: TPP NPARC (Childs et al. MCP 2019 4-parameter sigmoid + F-test)
# ==============================================================================
if (!(opts$temp_col %in% colnames(meta))) {
  fail(paste0("temp_col '", opts$temp_col, "' not found in metadata (required for mode=tpp)."))
}
temp_vec <- suppressWarnings(as.numeric(as.character(meta[[opts$temp_col]])))
if (any(!is.finite(temp_vec))) fail("Non-numeric or missing temperature values in --temp_col.")

t_case_u <- sort(unique(temp_vec[cond_vec == opts$case]))
t_ctrl_u <- sort(unique(temp_vec[cond_vec == opts$control]))
if (length(t_case_u) < opts$min_temps || length(t_ctrl_u) < opts$min_temps) {
  fail(paste0("Need >= ", opts$min_temps, " distinct temperatures per condition; found ",
              length(t_case_u), " in '", opts$case, "' and ", length(t_ctrl_u), " in '", opts$control, "'."))
}

# Normalize to relative soluble fraction vs lowest temperature per condition when intensities (linear/log2) or log2FC are provided
fin_vals <- mat[is.finite(mat)]
if (length(fin_vals) == 0L) fail("Input TPP matrix contains no finite numeric measurements.")
q95 <- stats::quantile(fin_vals, 0.95, names = FALSE)
q05 <- stats::quantile(fin_vals, 0.05, names = FALSE)
if (q95 > 5.0) {
  prot_scale <- infer_prot_scale(mat)
  is_log2_in <- identical(prot_scale, "log2")
  for (cond_lbl in c(opts$control, opts$case)) {
    c_cols <- which(cond_vec == cond_lbl)
    t_min_c <- min(temp_vec[c_cols])
    low_cols <- c_cols[abs(temp_vec[c_cols] - t_min_c) < 1e-6]
    if (length(low_cols) > 0L) {
      base_v <- rowMeans(mat[, low_cols, drop = FALSE], na.rm = TRUE)
      if (is_log2_in) {
        base_v[!is.finite(base_v)] <- NA_real_
        mat[, c_cols] <- 2^(sweep(mat[, c_cols, drop = FALSE], 1L, base_v, FUN = "-"))
      } else {
        base_v[!is.finite(base_v) | base_v <= 0] <- NA_real_
        mat[, c_cols] <- sweep(mat[, c_cols, drop = FALSE], 1L, base_v, FUN = "/")
      }
    }
  }
  warnings_list <- c(warnings_list,
    paste0("Detected ", if (is_log2_in) "log2" else "linear", " intensities; converted to relative soluble fraction vs lowest temperature per condition."))
} else if (q05 < -0.5) {
  mat <- 2^mat
  warnings_list <- c(warnings_list,
    "Detected log2 fold-change values (negative denatured tail); exponentiated via 2^x to linear soluble fraction.")
}

# Childs et al. (2019) NPARC sigmoid: f(T) = (1 - p) / (1 + exp(b - a / T)) + p
sigmoid_eval <- function(temp, a, b, p) {
  z <- pmin(pmax(b - a / temp, -50), 50)
  (1.0 - p) / (1.0 + exp(z)) + p
}

fit_tpp_sigmoid <- function(temp, y) {
  ok <- is.finite(temp) & is.finite(y)
  temp <- temp[ok]; y <- y[ok]
  if (length(temp) < 4L) return(NULL)
  t_lo <- min(temp); t_hi <- max(temp)
  obj <- function(par) {
    pred <- sigmoid_eval(temp, par[[1L]], par[[2L]], par[[3L]])
    sum((y - pred)^2)
  }
  # Multi-start over candidate melting points for global convergence
  t_grid <- stats::quantile(temp, probs = c(0.35, 0.50, 0.65), names = FALSE)
  best <- NULL
  for (tm0 in t_grid) {
    b0 <- 10.0
    a0 <- b0 * tm0
    p0 <- min(max(stats::quantile(y, 0.1, names = FALSE), 0.0), 0.4)
    res <- tryCatch(
      stats::optim(
        par = c(a0, b0, p0), fn = obj, method = "L-BFGS-B",
        lower = c(10.0, 0.5, 0.0), upper = c(15000.0, 120.0, 0.7),
        control = list(maxit = 200L)
      ),
      error = function(e) NULL
    )
    if (!is.null(res) && is.finite(res$value)) {
      if (is.null(best) || res$value < best$value) best <- res
    }
  }
  if (is.null(best)) return(NULL)
  a <- best$par[[1L]]; b <- best$par[[2L]]; p <- best$par[[3L]]
  # Exact melting point Tm where f(Tm) = 0.5 (when p < 0.5), else midpoint (1+p)/2 -> Tm = a / b
  tm <- if (p < 0.49) {
    val <- (1.0 - p) / (0.5 - p) - 1.0
    a / (b - log(max(val, 1e-6)))
  } else {
    a / b
  }
  if (!is.finite(tm) || tm < t_lo - 10 || tm > t_hi + 15) tm <- NA_real_
  list(a = a, b = b, p = p, tm = tm, rss = best$value, n = length(temp))
}

n_prot <- nrow(mat)
fit_rows <- vector("list", n_prot)
curve_params <- list()

for (i in seq_len(n_prot)) {
  y_all <- mat[i, ]
  idx_c <- which(cond_vec == opts$case & is.finite(y_all))
  idx_r <- which(cond_vec == opts$control & is.finite(y_all))
  if (length(unique(temp_vec[idx_c])) < opts$min_temps ||
      length(unique(temp_vec[idx_r])) < opts$min_temps) next

  f_null <- fit_tpp_sigmoid(temp_vec[c(idx_r, idx_c)], y_all[c(idx_r, idx_c)])
  f_ctrl <- fit_tpp_sigmoid(temp_vec[idx_r], y_all[idx_r])
  f_case <- fit_tpp_sigmoid(temp_vec[idx_c], y_all[idx_c])
  if (is.null(f_null) || is.null(f_ctrl) || is.null(f_case)) next

  rss0 <- f_null$rss
  rss1 <- f_ctrl$rss + f_case$rss
  # Ensure nested model non-negativity (guard minor optimizer tolerance)
  if (rss0 < rss1) rss0 <- rss1

  dtm <- if (is.finite(f_case$tm) && is.finite(f_ctrl$tm)) f_case$tm - f_ctrl$tm else NA_real_
  pid <- rownames(mat)[[i]]
  fit_rows[[i]] <- data.frame(
    protein = pid,
    n_obs = length(idx_r) + length(idx_c),
    tm_control = round(f_ctrl$tm, 3),
    tm_case = round(f_case$tm, 3),
    delta_tm = round(dtm, 3),
    plateau_control = round(f_ctrl$p, 4),
    plateau_case = round(f_case$p, 4),
    rss_null = rss0,
    rss_alt = rss1,
    rss_diff = rss0 - rss1,
    stringsAsFactors = FALSE
  )
  curve_params[[pid]] <- list(ctrl = f_ctrl, case = f_case, idx_r = idx_r, idx_c = idx_c, y = y_all)
}

fit_rows <- Filter(Negate(is.null), fit_rows)
if (length(fit_rows) == 0L) fail("No proteins had enough valid temperature points to fit TPP melting curves.")
res_df <- do.call(rbind, fit_rows)

# Childs et al. (2019) NPARC empirical-Bayes F-statistic calibration
# Estimate s0^2 = median(rss_alt) / df_alt_approx and effective (d1, d2) via chi-square moments
rss1_pos <- res_df$rss_alt[is.finite(res_df$rss_alt) & res_df$rss_alt > 1e-12]
df_alt_med <- max(stats::median(res_df$n_obs) - 6.0, 2.0)
if (length(rss1_pos) >= 5L) {
  s0_sq <- stats::median(rss1_pos) / df_alt_med
  # Estimate d1 from scaled rss_diff median via Wilson-Hilferty chi-square relation: median(chi2_d) ~= d - 2/3
  z_diff <- res_df$rss_diff / max(s0_sq, 1e-12)
  z_pos <- z_diff[is.finite(z_diff) & z_diff > 0]
  med_z <- if (length(z_pos) > 0L) stats::median(z_pos) else NA_real_
  d1 <- if (is.finite(med_z) && med_z > 0) min(max(med_z + 2.0 / 3.0, 2.0), 6.0) else 3.0
  d2 <- df_alt_med
} else {
  s0_sq <- if (length(rss1_pos) > 0L) mean(rss1_pos) / df_alt_med else 1e-4
  d1 <- 3.0
  d2 <- df_alt_med
}

f_stat <- (res_df$rss_diff / d1) / max(s0_sq, 1e-12)
pvals <- stats::pf(f_stat, df1 = d1, df2 = d2, lower.tail = FALSE)
fdrs <- stats::p.adjust(pvals, method = "BH")

res_df$f_stat_nparc <- round(f_stat, 4)
res_df$pvalue <- pvals
res_df$fdr <- fdrs
res_df$direction <- ifelse(
  is.finite(fdrs) & fdrs < opts$fdr & is.finite(res_df$delta_tm) & abs(res_df$delta_tm) >= opts$min_delta_tm,
  ifelse(res_df$delta_tm > 0, "Stabilized", "Destabilized"),
  "Unchanged"
)
res_df <- res_df[order(res_df$fdr, -res_df$f_stat_nparc), ]
rownames(res_df) <- NULL

res_tsv <- file.path(opts$output_dir, "tpp_stability_results.tsv")
write_tsv(res_df, res_tsv)

# --- Publication-grade 2-panel figure: Volcano + Top 4 melting curves ---
plot_v <- res_df[is.finite(res_df$delta_tm), , drop = FALSE]
plot_v$neglog10_fdr <- -log10(pmax(plot_v$fdr, 1e-300))
pal_dir <- c("Stabilized" = "#cc503e", "Destabilized" = "#1d6996", "Unchanged" = "#cbd5e1")
lbl_v <- head(plot_v[plot_v$direction != "Unchanged", , drop = FALSE], 10L)

p_vol <- ggplot(plot_v, aes(x = delta_tm, y = neglog10_fdr, color = direction)) +
  geom_point(alpha = 0.8, size = 1.9) +
  geom_hline(yintercept = -log10(opts$fdr), linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_vline(xintercept = c(-opts$min_delta_tm, opts$min_delta_tm), linetype = "dashed", color = "#475569", linewidth = 0.5) +
  scale_color_manual(values = pal_dir) +
  labs(
    title = paste0("A. TPP NPARC Thermal Shift (", opts$case, " vs ", opts$control, ")"),
    subtitle = sprintf("n=%d curves | Stabilized=%d, Destabilized=%d (FDR<%.2g, |dTm|>=%.1fC)",
                       nrow(res_df), sum(res_df$direction == "Stabilized"),
                       sum(res_df$direction == "Destabilized"), opts$fdr, opts$min_delta_tm),
    x = "Melting Point Shift (Delta Tm, C)",
    y = "-log10(NPARC BH FDR)",
    color = "Status"
  ) +
  theme_phi(base_size = 9.5)
if (nrow(lbl_v) > 0L) {
  p_vol <- p_vol + ggrepel::geom_text_repel(data = lbl_v, aes(label = protein), size = 2.8, show.legend = FALSE)
}

# Panel B: Top 4 melting curves
top_prots <- head(res_df$protein, 4L)
t_seq <- seq(min(temp_vec), max(temp_vec), length.out = 80L)
curve_df_list <- list(); pts_df_list <- list()
for (pid in top_prots) {
  cp <- curve_params[[pid]]
  if (is.null(cp)) next
  row_i <- res_df[res_df$protein == pid, , drop = FALSE]
  facet_lbl <- sprintf("%s (dTm=%+.1fC, FDR=%.2g)", pid,
                       ifelse(is.finite(row_i$delta_tm), row_i$delta_tm, 0), row_i$fdr)
  curve_df_list[[length(curve_df_list) + 1L]] <- rbind(
    data.frame(protein = facet_lbl, temp = t_seq, frac = sigmoid_eval(t_seq, cp$ctrl$a, cp$ctrl$b, cp$ctrl$p), condition = opts$control, stringsAsFactors = FALSE),
    data.frame(protein = facet_lbl, temp = t_seq, frac = sigmoid_eval(t_seq, cp$case$a, cp$case$b, cp$case$p), condition = opts$case, stringsAsFactors = FALSE)
  )
  pts_df_list[[length(pts_df_list) + 1L]] <- rbind(
    data.frame(protein = facet_lbl, temp = temp_vec[cp$idx_r], frac = cp$y[cp$idx_r], condition = opts$control, stringsAsFactors = FALSE),
    data.frame(protein = facet_lbl, temp = temp_vec[cp$idx_c], frac = cp$y[cp$idx_c], condition = opts$case, stringsAsFactors = FALSE)
  )
}
curve_df <- do.call(rbind, curve_df_list)
pts_df <- do.call(rbind, pts_df_list)
cond_cols <- stats::setNames(c("#1d6996", "#cc503e"), c(opts$control, opts$case))

p_curves <- ggplot() +
  geom_point(data = pts_df, aes(x = temp, y = frac, color = condition), size = 1.6, alpha = 0.75) +
  geom_line(data = curve_df, aes(x = temp, y = frac, color = condition), linewidth = 0.9) +
  facet_wrap(~ protein, ncol = 2L) +
  scale_color_manual(values = cond_cols) +
  labs(title = "B. Top Melting Curves (NPARC Fits)", x = "Temperature (C)", y = "Soluble Fraction", color = "Condition") +
  theme_phi(base_size = 9)

fig_png <- file.path(opts$output_dir, "tpp_stability_overview.png")
fig_list <- list(overview = fig_png)
if (requireNamespace("patchwork", quietly = TRUE)) {
  comb_p <- p_vol + p_curves + patchwork::plot_layout(widths = c(1.0, 1.15))
  save_ggplot(comb_p, fig_png, width = 13.0, height = 5.6, dpi = 300)
} else {
  save_ggplot(p_vol, fig_png, width = 8.0, height = 5.6, dpi = 300)
  fig_curves <- file.path(opts$output_dir, "tpp_top_curves.png")
  save_ggplot(p_curves, fig_curves, width = 8.4, height = 6.0, dpi = 300)
  write_artifact(fig_curves, tool = "prot_tpp_stability.R", title = "TPP Top Melting Curves", inputs = c(opts$input, opts$metadata))
  fig_list$top_curves <- fig_curves
}

write_artifact(res_tsv, tool = "prot_tpp_stability.R", title = "TPP NPARC Stability Results", inputs = c(opts$input, opts$metadata))
write_artifact(fig_png, tool = "prot_tpp_stability.R", title = "TPP NPARC Stability Overview", inputs = c(opts$input, opts$metadata))

emit(list(
  tool = "prot_tpp_stability.R",
  mode = "tpp",
  input = opts$input,
  metadata = opts$metadata,
  case = opts$case,
  control = opts$control,
  n_proteins_tested = nrow(res_df),
  nparc_s0_sq = round(s0_sq, 6),
  nparc_df1 = round(d1, 3),
  nparc_df2 = round(d2, 3),
  n_stabilized = sum(res_df$direction == "Stabilized"),
  n_destabilized = sum(res_df$direction == "Destabilized"),
  top_targets = head(res_df[res_df$direction != "Unchanged", , drop = FALSE], 15L),
  warnings = as.list(warnings_list),
  tables = list(stability_results = res_tsv),
  figures = fig_list
))
