#!/usr/bin/env Rscript
# prot_de.R — Differential protein abundance powered by limma (empirical-Bayes
# moderated linear model with covariates & paired blocking) AND optional DEqMS
# (peptide/PSM-count-dependent variance moderation via DEqMS::spectraCounteBayes),
# plus Welch / Mann-Whitney options, volcano plot, and MA plot.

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
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE),
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition"),
  list(flag = "--case", dest = "case", type = "character", required = TRUE),
  list(flag = "--control", dest = "control", type = "character", required = TRUE),
  list(flag = "--method", dest = "method", type = "character", default = "moderated_t"),
  list(flag = "--peptide_counts", dest = "peptide_counts", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--paired_col", dest = "paired_col", type = "character", default = NULL),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05),
  list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Proteomics differential abundance via limma / DEqMS / Welch / Mann-Whitney")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$input)
det <- detect_prot_columns(df, opts$id_col)
ids <- make.unique(trimws(as.character(df[[det$id_col]])))
mat <- as.matrix(apply(df[, det$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
rownames(mat) <- ids
colnames(mat) <- det$clean_names

meta <- read_table(opts$metadata)
scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
meta[[scol]] <- trimws(as.character(meta[[scol]]))
meta[[opts$group_col]] <- trimws(as.character(meta[[opts$group_col]]))
meta <- meta[meta[[scol]] %in% colnames(mat) & meta[[opts$group_col]] %in% c(opts$case, opts$control), , drop = FALSE]
meta <- meta[!duplicated(meta[[scol]]), , drop = FALSE]

case_s <- meta[[scol]][meta[[opts$group_col]] == opts$case]
ctrl_s <- meta[[scol]][meta[[opts$group_col]] == opts$control]
if (length(case_s) < 2L || length(ctrl_s) < 2L) fail("Need >= 2 samples per group for differential proteomics.")

meta$.grp <- factor(meta[[opts$group_col]], levels = c(opts$control, opts$case))
use_s <- meta[[scol]]
mat <- mat[, use_s, drop = FALSE]

meth <- tolower(trimws(opts$method))
engine_used <- meth

if (meth %in% c("moderated_t", "deqms", "limma")) {
  terms <- c(".grp")
  if (!is.null(opts$paired_col) && opts$paired_col %in% colnames(meta)) {
    meta$.pair <- as.factor(trimws(as.character(meta[[opts$paired_col]])))
    terms <- c(terms, ".pair")
  }
  if (length(opts$covariates) > 0L) {
    cov_safe <- make.names(opts$covariates, unique = TRUE)
    for (i in seq_along(opts$covariates)) {
      v <- meta[[opts$covariates[[i]]]]
      nv <- suppressWarnings(as.numeric(v))
      meta[[cov_safe[[i]]]] <- if (sum(!is.na(nv)) >= 0.85 * nrow(meta) && length(unique(nv[!is.na(nv)])) > 3L) nv else as.factor(trimws(as.character(v)))
    }
    terms <- c(terms, cov_safe)
  }
  design <- stats::model.matrix(stats::as.formula(paste0("~ ", paste(terms, collapse = " + "))), data = meta)
  fit <- limma::lmFit(mat, design)
  fit <- limma::eBayes(fit, robust = TRUE, trend = TRUE)
  coef_idx <- which(colnames(design) == paste0(".grp", opts$case))[[1L]]

  # Upgrade to DEqMS if peptide_counts table provided and DEqMS installed
  if (!is.null(opts$peptide_counts) && file.exists(opts$peptide_counts) && requireNamespace("DEqMS", quietly = TRUE)) {
    pc <- read_table(opts$peptide_counts)
    p_map <- setNames(pmax(1L, as.integer(pc[[2L]])), as.character(pc[[1L]]))
    fit$count <- ifelse(rownames(mat) %in% names(p_map), p_map[rownames(mat)], 1L)
    fit <- DEqMS::spectraCounteBayes(fit)
    tt <- DEqMS::outputResult(fit, coef_col = coef_idx)
    res_df <- data.frame(
      protein_id = rownames(tt),
      log2fc = round(tt$logFC, 5),
      ave_expr = round(tt$AveExpr, 4),
      t_stat = round(tt$sca.t, 4),
      pvalue = signif(tt$sca.P.Value, 4),
      fdr = signif(tt$sca.adj.pval, 4),
      n_peptides = as.integer(fit$count[rownames(tt)]),
      stringsAsFactors = FALSE
    )
    engine_used <- "DEqMS"
  } else {
    tt <- limma::topTable(fit, coef = coef_idx, number = Inf, sort.by = "none")
    res_df <- data.frame(
      protein_id = rownames(tt),
      log2fc = round(tt$logFC, 5),
      ave_expr = round(tt$AveExpr, 4),
      t_stat = round(tt$t, 4),
      pvalue = signif(tt$P.Value, 4),
      fdr = signif(tt$adj.P.Val, 4),
      stringsAsFactors = FALSE
    )
    engine_used <- "limma_eBayes"
  }
} else {
  # Welch t-test or Mann-Whitney U
  c_idx <- which(meta$.grp == opts$case)
  r_idx <- which(meta$.grp == opts$control)
  rows <- lapply(seq_len(nrow(mat)), function(i) {
    x <- mat[i, c_idx]; y <- mat[i, r_idx]
    x <- x[is.finite(x)]; y <- y[is.finite(y)]
    lfc <- mean(x) - mean(y); ave <- mean(c(x, y))
    if (length(x) < 2L || length(y) < 2L) return(c(lfc, ave, NA_real_, NA_real_))
    tst <- if (meth == "mannwhitney") stats::wilcox.test(x, y) else stats::t.test(x, y)
    c(lfc, ave, as.numeric(tst$statistic), as.numeric(tst$p.value))
  })
  m_res <- do.call(rbind, rows)
  res_df <- data.frame(
    protein_id = rownames(mat),
    log2fc = round(m_res[, 1L], 5),
    ave_expr = round(m_res[, 2L], 4),
    stat = round(m_res[, 3L], 4),
    pvalue = signif(m_res[, 4L], 4),
    fdr = signif(stats::p.adjust(m_res[, 4L], method = "BH"), 4),
    stringsAsFactors = FALSE
  )
}

res_df$status <- ifelse(res_df$fdr < opts$fdr & res_df$log2fc >= opts$log2fc, "Up",
                 ifelse(res_df$fdr < opts$fdr & res_df$log2fc <= -opts$log2fc, "Down", "NS"))
res_df <- res_df[order(res_df$pvalue), , drop = FALSE]

out_tsv <- file.path(opts$output_dir, "de_results.tsv")
write_tsv(res_df, out_tsv)

# Volcano + MA plot
plot_df <- res_df[is.finite(res_df$log2fc) & is.finite(res_df$pvalue), , drop = FALSE]
plot_df$neg_log10_p <- -log10(pmax(1e-300, plot_df$pvalue))
pal_de <- c("Up" = "#cc503e", "Down" = "#1d6996", "NS" = "grey75")

p_vol <- ggplot2::ggplot(plot_df, ggplot2::aes(x = log2fc, y = neg_log10_p, color = status)) +
  ggplot2::geom_point(alpha = 0.7, size = 1.8) +
  ggplot2::geom_vline(xintercept = c(-opts$log2fc, opts$log2fc), linetype = "dashed", color = "#475569") +
  ggplot2::scale_color_manual(values = pal_de) +
  ggplot2::labs(title = paste0("Volcano (", opts$case, " vs ", opts$control, ", ", engine_used, ")"),
                subtitle = sprintf("Up: %d | Down: %d (FDR < %.2f, |log2FC| >= %.1f)", sum(res_df$status == "Up"), sum(res_df$status == "Down"), opts$fdr, opts$log2fc),
                x = "Log2 Fold Change", y = expression(-log[10](P-value)), color = NULL) +
  theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")

p_ma <- ggplot2::ggplot(plot_df, ggplot2::aes(x = ave_expr, y = log2fc, color = status)) +
  ggplot2::geom_point(alpha = 0.7, size = 1.8) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#475569") +
  ggplot2::scale_color_manual(values = pal_de) +
  ggplot2::labs(title = "MA Plot", x = "Average Log2 Intensity", y = "Log2 Fold Change", color = NULL) +
  theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")

fig_vol <- file.path(opts$output_dir, "de_volcano_ma.png")
save_ggplot(p_vol + p_ma, fig_vol, width = 11.4, height = 5.4)

art <- write_artifact(out_tsv, "prot_de", paste0("Differential Proteomics Results (", engine_used, ")"), inputs = opts$input)

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  engine = engine_used,
  contrast = paste0(opts$case, "_vs_", opts$control),
  n_tested = nrow(res_df),
  n_up = sum(res_df$status == "Up"),
  n_down = sum(res_df$status == "Down"),
  de_results_tsv = normalizePath(out_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_vol, mustWork = FALSE)),
  artifacts = list(art)
))
