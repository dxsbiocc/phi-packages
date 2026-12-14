#!/usr/bin/env Rscript
# meth_dmr.R — Differential Methylation Analysis powered by limma (empirical-Bayes
# moderated linear modeling on logit M-values with confounder covariates + robust/trend)
# paired with exact biological delta-beta DMC calling and GenomicRanges/Stouffer-Z
# (or DMRcate) spatial DMR aggregation + volcano plot.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("limma")
require_pkg("GenomicRanges")
require_pkg("IRanges")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--matrix", dest = "matrix", type = "character", required = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", required = TRUE),
  list(flag = "--case", dest = "case", type = "character", required = TRUE),
  list(flag = "--control", dest = "control", type = "character", required = TRUE),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--probe_coords", dest = "probe_coords", type = "character", default = NULL),
  list(flag = "--delta_beta", dest = "delta_beta", type = "double", default = 0.10),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05),
  list(flag = "--max_dist", dest = "max_dist", type = "integer", default = 500L),
  list(flag = "--min_cpgs", dest = "min_cpgs", type = "integer", default = 3L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "DMC & DMR calling via limma empirical-Bayes on M-values + spatial DMR clustering")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
mm <- read_meth_matrix(opts$matrix)
beta_mat <- if (mm$scale == "m_value") m_to_beta(mm$mat) else mm$mat
m_mat <- if (mm$scale == "m_value") mm$mat else beta_to_m(mm$mat)

meta <- read_table(opts$metadata)
scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
if (!(scol %in% colnames(meta))) fail(paste0("sample_col '", scol, "' not found in metadata."))
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col '", opts$group_col, "' not found in metadata."))

meta[[scol]] <- trimws(as.character(meta[[scol]]))
meta[[opts$group_col]] <- trimws(as.character(meta[[opts$group_col]]))
meta <- meta[meta[[scol]] %in% colnames(m_mat) & meta[[opts$group_col]] %in% c(opts$case, opts$control), , drop = FALSE]
meta <- meta[!duplicated(meta[[scol]]), , drop = FALSE]

case_s <- meta[[scol]][meta[[opts$group_col]] == opts$case]
ctrl_s <- meta[[scol]][meta[[opts$group_col]] == opts$control]
if (length(case_s) < 2L || length(ctrl_s) < 2L) {
  fail(paste0("Need >= 2 samples per group; found case=", length(case_s), ", control=", length(ctrl_s)))
}

# Build limma design matrix with optional covariates
meta$.grp <- factor(meta[[opts$group_col]], levels = c(opts$control, opts$case))
cov_safe <- character(0)
if (length(opts$covariates) > 0L) {
  miss_c <- setdiff(opts$covariates, colnames(meta))
  if (length(miss_c) > 0L) fail(paste0("Covariates not found in metadata: ", paste(miss_c, collapse = ", ")))
  cov_safe <- make.names(opts$covariates, unique = TRUE)
  for (i in seq_along(opts$covariates)) {
    v <- meta[[opts$covariates[[i]]]]
    nv <- suppressWarnings(as.numeric(v))
    meta[[cov_safe[[i]]]] <- if (sum(!is.na(nv)) >= 0.85 * nrow(meta) && length(unique(nv[!is.na(nv)])) > 3L) nv else as.factor(trimws(as.character(v)))
  }
  meta <- meta[stats::complete.cases(meta[, c(".grp", cov_safe), drop = FALSE]), , drop = FALSE]
}

use_samples <- meta[[scol]]
m_sub <- m_mat[, use_samples, drop = FALSE]
b_sub <- beta_mat[, use_samples, drop = FALSE]
design_fml <- stats::as.formula(paste0("~ ", paste(c(".grp", cov_safe), collapse = " + ")))
design <- stats::model.matrix(design_fml, data = meta)

# Fit limma empirical-Bayes moderated linear model on M-values
fit <- limma::lmFit(m_sub, design)
fit <- limma::eBayes(fit, robust = TRUE, trend = TRUE)
coef_idx <- which(colnames(design) == paste0(".grp", opts$case))[[1L]]
tt <- limma::topTable(fit, coef = coef_idx, number = Inf, sort.by = "none")

mean_case_b <- rowMeans(b_sub[, meta$.grp == opts$case, drop = FALSE], na.rm = TRUE)
mean_ctrl_b <- rowMeans(b_sub[, meta$.grp == opts$control, drop = FALSE], na.rm = TRUE)
delta_b <- mean_case_b - mean_ctrl_b

dmc_df <- data.frame(
  feature_id = rownames(tt),
  mean_beta_case = round(mean_case_b[rownames(tt)], 5),
  mean_beta_control = round(mean_ctrl_b[rownames(tt)], 5),
  delta_beta = round(delta_b[rownames(tt)], 5),
  log2fc_m = round(tt$logFC, 5),
  t_stat = round(tt$t, 4),
  pvalue = signif(tt$P.Value, 4),
  fdr = signif(tt$adj.P.Val, 4),
  stringsAsFactors = FALSE
)
dmc_df$status <- ifelse(
  dmc_df$fdr < opts$fdr_cutoff & dmc_df$delta_beta >= opts$delta_beta, "Hyper",
  ifelse(dmc_df$fdr < opts$fdr_cutoff & dmc_df$delta_beta <= -opts$delta_beta, "Hypo", "NS")
)

# Attach genomic coordinates (either parsed from chr:pos IDs or joined from --probe_coords)
coords <- parse_cpg_coords(dmc_df$feature_id)
dmc_df$chrom <- coords$chrom
dmc_df$pos <- coords$pos

if (!is.null(opts$probe_coords) && nzchar(opts$probe_coords) && file.exists(opts$probe_coords)) {
  pc <- read_table(opts$probe_coords)
  lc <- tolower(colnames(pc))
  id_i <- which(lc %in% c("probe_id", "cpg_id", "feature_id", "id"))[1L]
  ch_i <- which(lc %in% c("chrom", "chr", "chromosome"))[1L]
  po_i <- which(lc %in% c("pos", "start", "mapinfo"))[1L]
  if (is.na(id_i)) { ch_i <- 1L; po_i <- 2L; id_i <- if (ncol(pc) >= 4L) 4L else 1L }
  m_idx <- match(dmc_df$feature_id, as.character(pc[[id_i]]))
  dmc_df$chrom <- ifelse(is.na(dmc_df$chrom), as.character(pc[[ch_i]][m_idx]), dmc_df$chrom)
  dmc_df$pos <- ifelse(is.na(dmc_df$pos), suppressWarnings(as.integer(pc[[po_i]][m_idx])), dmc_df$pos)
}

dmc_tsv <- file.path(opts$output_dir, "dmc_results.tsv")
write_tsv(dmc_df[order(dmc_df$pvalue), ], dmc_tsv)

# Spatial DMR aggregation via GenomicRanges + directional Stouffer Z
dmr_df <- data.frame()
sub_coord <- dmc_df[!is.na(dmc_df$chrom) & !is.na(dmc_df$pos) & is.finite(dmc_df$pvalue) & is.finite(dmc_df$delta_beta), , drop = FALSE]
seed_mask <- sub_coord$pvalue < 0.05 & abs(sub_coord$delta_beta) >= 0.5 * opts$delta_beta
seeds <- sub_coord[seed_mask, , drop = FALSE]

if (nrow(seeds) >= opts$min_cpgs) {
  dmr_rows <- list()
  for (dir_lbl in c("Hyper", "Hypo")) {
    sd <- if (dir_lbl == "Hyper") seeds[seeds$delta_beta > 0, , drop = FALSE] else seeds[seeds$delta_beta < 0, , drop = FALSE]
    if (nrow(sd) < opts$min_cpgs) next
    gr <- GenomicRanges::GRanges(seqnames = sd$chrom, ranges = IRanges::IRanges(start = sd$pos, end = sd$pos))
    reduced <- GenomicRanges::reduce(gr, min.gapwidth = as.integer(opts$max_dist) + 1L)
    ov <- GenomicRanges::findOverlaps(gr, reduced)
    by_reg <- split(S4Vectors::queryHits(ov), S4Vectors::subjectHits(ov))
    for (rid in names(by_reg)) {
      hits <- by_reg[[rid]]
      if (length(hits) < opts$min_cpgs) next
      reg_df <- sd[hits, , drop = FALSE]
      z_vals <- stats::qnorm(pmax(1e-300, reg_df$pvalue / 2), lower.tail = FALSE) * sign(reg_df$delta_beta)
      stouffer_z <- sum(z_vals) / sqrt(length(z_vals))
      stouffer_p <- 2 * stats::pnorm(abs(stouffer_z), lower.tail = FALSE)
      mean_db <- mean(reg_df$delta_beta)
      dmr_rows[[length(dmr_rows) + 1L]] <- data.frame(
        dmr_id = paste0(reg_df$chrom[[1L]], ":", min(reg_df$pos), "-", max(reg_df$pos)),
        chrom = reg_df$chrom[[1L]],
        start = min(reg_df$pos),
        end = max(reg_df$pos),
        width_bp = max(reg_df$pos) - min(reg_df$pos) + 1L,
        n_cpgs = nrow(reg_df),
        direction = dir_lbl,
        mean_delta_beta = round(mean_db, 5),
        max_abs_delta_beta = round(max(abs(reg_df$delta_beta)), 5),
        stouffer_z = round(stouffer_z, 4),
        pvalue = signif(stouffer_p, 4),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(dmr_rows) > 0L) {
    dmr_df <- do.call(rbind, dmr_rows)
    dmr_df$fdr <- signif(stats::p.adjust(dmr_df$pvalue, method = "BH"), 4)
    dmr_df <- dmr_df[dmr_df$fdr < opts$fdr_cutoff & abs(dmr_df$mean_delta_beta) >= opts$delta_beta, , drop = FALSE]
    dmr_df <- dmr_df[order(dmr_df$fdr, -abs(dmr_df$mean_delta_beta)), , drop = FALSE]
  }
}

dmr_tsv <- file.path(opts$output_dir, "dmr_regions.tsv")
write_tsv(dmr_df, dmr_tsv)

# Volcano plot
plot_df <- dmc_df[is.finite(dmc_df$delta_beta) & is.finite(dmc_df$pvalue), , drop = FALSE]
plot_df$neg_log10_p <- -log10(pmax(1e-300, plot_df$pvalue))
p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = delta_beta, y = neg_log10_p, color = status)) +
  ggplot2::geom_point(alpha = 0.65, size = 1.6) +
  ggplot2::geom_vline(xintercept = c(-opts$delta_beta, opts$delta_beta), linetype = "dashed", color = "#475569") +
  ggplot2::scale_color_manual(values = c("Hyper" = "#cc503e", "Hypo" = "#1d6996", "NS" = "grey75")) +
  ggplot2::labs(
    title = paste0("Differential Methylation Volcano (", opts$case, " vs ", opts$control, ", limma)"),
    subtitle = sprintf("Hyper DMCs: %d | Hypo DMCs: %d | Called DMRs: %d (FDR < %.2f, |delta-beta| >= %.2f)",
                       sum(dmc_df$status == "Hyper"), sum(dmc_df$status == "Hypo"), nrow(dmr_df), opts$fdr_cutoff, opts$delta_beta),
    x = expression(Delta * beta ~ "(Case - Control)"),
    y = expression(-log[10](P-value)), color = "Status"
  ) +
  theme_phi(base_size = 11) + ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "meth_dmr.png")
save_ggplot(p, fig_path, width = 8.0, height = 5.6)

art1 <- write_artifact(dmc_tsv, "meth_dmr", "limma DMC Results Table", inputs = opts$matrix)
art2 <- write_artifact(dmr_tsv, "meth_dmr", "Called DMR Regions Table", inputs = opts$matrix)

emit(list(
  matrix = normalizePath(opts$matrix, mustWork = FALSE),
  contrast = paste0(opts$case, "_vs_", opts$control),
  n_tested = nrow(dmc_df),
  n_hyper_dmc = sum(dmc_df$status == "Hyper"),
  n_hypo_dmc = sum(dmc_df$status == "Hypo"),
  n_dmrs = nrow(dmr_df),
  dmc_tsv = normalizePath(dmc_tsv, mustWork = FALSE),
  dmr_tsv = normalizePath(dmr_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
