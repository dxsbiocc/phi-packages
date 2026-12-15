#!/usr/bin/env Rscript
# prot_ptm.R — Site-level PTM / phosphoproteomics differential analysis via limma
# with optional total-protein abundance normalization (site_log2 - protein_log2),
# covariate/paired modeling, and Kinase-Substrate Enrichment Analysis (KSEA z-score + BH FDR).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("limma")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--ptm_matrix", dest = "ptm_matrix", type = "character", required = TRUE),
  list(flag = "--protein_matrix", dest = "protein_matrix", type = "character", default = NULL),
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE),
  list(flag = "--site_col", dest = "site_col", type = "character", default = NULL),
  list(flag = "--protein_col", dest = "protein_col", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition"),
  list(flag = "--case", dest = "case", type = "character", required = TRUE),
  list(flag = "--control", dest = "control", type = "character", required = TRUE),
  list(flag = "--kinase_table", dest = "kinase_table", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--paired_col", dest = "paired_col", type = "character", default = NULL),
  list(flag = "--min_substrates", dest = "min_substrates", type = "integer", default = 3L),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05),
  list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "PTM/phosphoproteomics site-level limma DE + total-protein normalization + KSEA")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$ptm_matrix)
det <- detect_prot_columns(df, opts$site_col)
site_ids <- make.unique(trimws(as.character(df[[det$id_col]])))
mat <- as.matrix(apply(df[, det$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
rownames(mat) <- site_ids
colnames(mat) <- det$clean_names
if (infer_prot_scale(mat) == "raw_intensity") { mat[mat <= 0] <- NA_real_; mat <- log2(mat) }

# Optional total-protein abundance normalization (site_log2 - protein_log2)
n_prot_norm <- 0L
if (!is.null(opts$protein_matrix) && nzchar(opts$protein_matrix) && file.exists(opts$protein_matrix)) {
  pdf <- read_table(opts$protein_matrix)
  pdet <- detect_prot_columns(pdf)
  pmat <- as.matrix(apply(pdf[, pdet$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
  rownames(pmat) <- make.unique(trimws(as.character(pdf[[pdet$id_col]])))
  colnames(pmat) <- pdet$clean_names
  if (infer_prot_scale(pmat) == "raw_intensity") { pmat[pmat <= 0] <- NA_real_; pmat <- log2(pmat) }

  parent_prot <- if (!is.null(opts$protein_col) && opts$protein_col %in% colnames(df)) {
    trimws(as.character(df[[opts$protein_col]]))
  } else {
    sub("[_:].*$", "", site_ids)
  }
  shared_s <- intersect(colnames(mat), colnames(pmat))
  if (length(shared_s) >= 2L) {
    matched_p <- match(parent_prot, rownames(pmat))
    ok <- !is.na(matched_p)
    n_prot_norm <- sum(ok)
    if (n_prot_norm > 0L) {
      mat[ok, shared_s] <- mat[ok, shared_s, drop = FALSE] - pmat[matched_p[ok], shared_s, drop = FALSE]
    }
  }
}

meta <- read_table(opts$metadata)
scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
meta[[scol]] <- trimws(as.character(meta[[scol]]))
meta[[opts$group_col]] <- trimws(as.character(meta[[opts$group_col]]))
meta <- meta[meta[[scol]] %in% colnames(mat) & meta[[opts$group_col]] %in% c(opts$case, opts$control), , drop = FALSE]
meta <- meta[!duplicated(meta[[scol]]), , drop = FALSE]
if (sum(meta[[opts$group_col]] == opts$case) < 2L || sum(meta[[opts$group_col]] == opts$control) < 2L) {
  fail("Need >= 2 samples per group for PTM differential analysis.")
}

meta$.grp <- factor(meta[[opts$group_col]], levels = c(opts$control, opts$case))
mat <- mat[, meta[[scol]], drop = FALSE]
terms <- c(".grp")
if (!is.null(opts$paired_col) && opts$paired_col %in% colnames(meta)) {
  meta$.pair <- as.factor(trimws(as.character(meta[[opts$paired_col]])))
  terms <- c(terms, ".pair")
}
if (length(opts$covariates) > 0L) {
  cov_safe <- make.names(opts$covariates, unique = TRUE)
  for (i in seq_along(opts$covariates)) meta[[cov_safe[[i]]]] <- meta[[opts$covariates[[i]]]]
  terms <- c(terms, cov_safe)
}
design <- stats::model.matrix(stats::as.formula(paste0("~ ", paste(terms, collapse = " + "))), data = meta)
fit <- limma::eBayes(limma::lmFit(mat, design), robust = TRUE, trend = TRUE)
coef_idx <- which(colnames(design) == paste0(".grp", opts$case))[[1L]]
tt <- limma::topTable(fit, coef = coef_idx, number = Inf, sort.by = "none")

ptm_df <- data.frame(
  site_id = rownames(tt),
  log2fc = round(tt$logFC, 5),
  ave_expr = round(tt$AveExpr, 4),
  t_stat = round(tt$t, 4),
  pvalue = signif(tt$P.Value, 4),
  fdr = signif(tt$adj.P.Val, 4),
  stringsAsFactors = FALSE
)
ptm_df$status <- ifelse(ptm_df$fdr < opts$fdr & ptm_df$log2fc >= opts$log2fc, "Up",
                 ifelse(ptm_df$fdr < opts$fdr & ptm_df$log2fc <= -opts$log2fc, "Down", "NS"))
ptm_df <- ptm_df[order(ptm_df$pvalue), , drop = FALSE]
ptm_tsv <- file.path(opts$output_dir, "ptm_de_results.tsv")
write_tsv(ptm_df, ptm_tsv)

# Optional KSEA (Casado et al. 2013 z-score = (mean_sub - mean_all) * sqrt(m) / sd_all)
ksea_tsv <- NULL
figures <- character(0)
if (!is.null(opts$kinase_table) && nzchar(opts$kinase_table) && file.exists(opts$kinase_table)) {
  kt <- read_table(opts$kinase_table)
  lc <- tolower(colnames(kt))
  k_col <- colnames(kt)[which(lc %in% c("kinase", "enzyme", "source"))[1L]]
  s_col <- colnames(kt)[which(lc %in% c("site_id", "substrate", "target", "site"))[1L]]
  if (!is.na(k_col) && !is.na(s_col)) {
    lfc_map <- setNames(ptm_df$log2fc, ptm_df$site_id)
    mu_all <- mean(ptm_df$log2fc, na.rm = TRUE)
    sd_all <- stats::sd(ptm_df$log2fc, na.rm = TRUE)
    by_k <- lapply(
      split(as.character(kt[[s_col]]), as.character(kt[[k_col]])),
      function(x) unique(x[!is.na(x) & nzchar(trimws(x))])
    )
    k_rows <- lapply(names(by_k), function(kin) {
      subs <- intersect(by_k[[kin]], names(lfc_map))
      m <- length(subs)
      if (m < opts$min_substrates || !is.finite(sd_all) || sd_all <= 0) return(NULL)
      z <- (mean(lfc_map[subs], na.rm = TRUE) - mu_all) * sqrt(m) / sd_all
      p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
      data.frame(kinase = kin, n_substrates = m, mean_log2fc = round(mean(lfc_map[subs], na.rm = TRUE), 4),
                 ksea_z = round(z, 4), pvalue = signif(p, 4), stringsAsFactors = FALSE)
    })
    k_rows <- Filter(Negate(is.null), k_rows)
    if (length(k_rows) > 0L) {
      ksea_df <- do.call(rbind, k_rows)
      ksea_df$fdr <- signif(stats::p.adjust(ksea_df$pvalue, method = "BH"), 4)
      ksea_df <- ksea_df[order(ksea_df$pvalue), , drop = FALSE]
      ksea_tsv <- file.path(opts$output_dir, "ksea_results.tsv")
      write_tsv(ksea_df, ksea_tsv)

      top_k <- head(ksea_df, 20L)
      top_k$kinase <- factor(top_k$kinase, levels = rev(top_k$kinase))
      top_k$dir <- ifelse(top_k$ksea_z > 0, "Activated", "Inhibited")
      pk <- ggplot2::ggplot(top_k, ggplot2::aes(x = ksea_z, y = kinase, fill = dir)) +
        ggplot2::geom_vline(xintercept = 0, color = "#475569") +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::scale_fill_manual(values = c("Activated" = "#cc503e", "Inhibited" = "#1d6996")) +
        ggplot2::labs(title = "Kinase-Substrate Enrichment Analysis (KSEA)", x = "KSEA Z-score", y = NULL, fill = NULL) +
        theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")
      fig_k <- file.path(opts$output_dir, "ksea_barplot.png")
      save_ggplot(pk, fig_k, width = 7.6, height = max(4.2, 0.34 * nrow(top_k) + 1.8))
      figures <- c(figures, fig_k)
    }
  }
}

art <- write_artifact(ptm_tsv, "prot_ptm", "PTM Differential Analysis Results", inputs = opts$ptm_matrix)

emit(list(
  ptm_matrix = normalizePath(opts$ptm_matrix, mustWork = FALSE),
  n_sites_tested = nrow(ptm_df),
  n_sites_protein_normalized = n_prot_norm,
  n_up = sum(ptm_df$status == "Up"),
  n_down = sum(ptm_df$status == "Down"),
  ptm_de_tsv = normalizePath(ptm_tsv, mustWork = FALSE),
  ksea_tsv = if (!is.null(ksea_tsv)) normalizePath(ksea_tsv, mustWork = FALSE) else NULL,
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = list(art)
))
