#!/usr/bin/env Rscript
# Univariate differential abundance for metabolomics: Welch/Wilcoxon, paired tests,
# Kruskal-Wallis/ANOVA, and limma empirical Bayes covariate-adjusted models + BH FDR + volcano.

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
  list(flag = "--metadata", dest = "metadata", type = "character", required = TRUE,
       help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Biological group column in metadata (default group)"),
  list(flag = "--case", dest = "case", type = "character", default = NULL,
       help = "Case / treatment group level (numerator of log2FC)"),
  list(flag = "--control", dest = "control", type = "character", default = NULL,
       help = "Control / reference group level (denominator of log2FC)"),
  list(flag = "--test", dest = "test", type = "character", default = "auto",
       help = "Statistical test: auto, welch, wilcox, limma, anova, kruskal"),
  list(flag = "--pair_col", dest = "pair_col", type = "character", default = NULL,
       help = "Optional subject/donor ID column for paired 2-group tests or limma blocking"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Optional comma-separated covariate columns (uses limma linear model)"),
  list(flag = "--logged", dest = "logged", type = "logical", default = TRUE,
       help = "Whether input intensities are log-transformed (default true)"),
  list(flag = "--log_base", dest = "log_base", type = "double", default = 2.0,
       help = "Log base when --logged true (default 2; use 10 for log10)"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05,
       help = "BH FDR significance cutoff (default 0.05)"),
  list(flag = "--lfc_cutoff", dest = "lfc_cutoff", type = "double", default = 1.0,
       help = "Absolute log2FC cutoff for volcano highlighting (default 1.0)"),
  list(flag = "--qc_label", dest = "qc_label", type = "character", default = NULL,
       help = "Explicit pooled QC group label to exclude"),
  list(flag = "--blank_label", dest = "blank_label", type = "character", default = NULL,
       help = "Explicit blank group label to exclude"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for univariate_results.tsv and volcano_plot.png")
), description = "Run scale-aware univariate differential abundance tests with BH FDR")

ft <- read_feature_table(opts$input)
mat <- ft$intensity_mat
meta <- read_metadata_table(opts$metadata, opts$sample_col)
mdf <- meta$df
scol <- meta$sample_col

if (!(opts$group_col %in% colnames(mdf))) {
  fail(sprintf("group_col '%s' not found in metadata.", opts$group_col))
}

common <- intersect(colnames(mat), mdf[[scol]])
qc_info <- detect_qc_blank(
  common, meta_df = mdf[match(common, mdf[[scol]]), , drop = FALSE],
  sample_col = scol, group_col = opts$group_col,
  qc_label = opts$qc_label, blank_label = opts$blank_label
)
bio_samples <- qc_info$bio
if (length(bio_samples) < 3L) fail("Fewer than 3 biological samples available for univariate testing.")

mat <- mat[, bio_samples, drop = FALSE]
mdf <- mdf[match(bio_samples, mdf[[scol]]), , drop = FALSE]
groups <- trimws(as.character(mdf[[opts$group_col]]))
uniq_grps <- unique(groups[!is.na(groups) & nzchar(groups)])
if (length(uniq_grps) < 2L) fail("Need at least 2 biological groups for differential testing.")

covs <- split_csv_arg(opts$covariates)
for (cv in covs) {
  if (!(cv %in% colnames(mdf))) fail(sprintf("Covariate column '%s' not found in metadata.", cv))
}
has_pair <- !is.null(opts$pair_col) && nzchar(opts$pair_col)
if (has_pair && !(opts$pair_col %in% colnames(mdf))) {
  fail(sprintf("pair_col '%s' not found in metadata.", opts$pair_col))
}

# Determine 2-group contrast vs multi-group test
is_two_group <- (!is.null(opts$case) && nzchar(opts$case) && !is.null(opts$control) && nzchar(opts$control)) ||
                (length(uniq_grps) == 2L)

case_lvl <- NULL
ctrl_lvl <- NULL
if (is_two_group) {
  if (!is.null(opts$case) && nzchar(opts$case) && !is.null(opts$control) && nzchar(opts$control)) {
    case_lvl <- trimws(opts$case)
    ctrl_lvl <- trimws(opts$control)
    if (!(case_lvl %in% uniq_grps) || !(ctrl_lvl %in% uniq_grps)) {
      fail(sprintf("Requested contrast %s vs %s not found in groups: %s",
                   case_lvl, ctrl_lvl, paste(uniq_grps, collapse = ", ")))
    }
    keep_s <- groups %in% c(case_lvl, ctrl_lvl)
    mat <- mat[, keep_s, drop = FALSE]
    mdf <- mdf[keep_s, , drop = FALSE]
    groups <- groups[keep_s]
  } else {
    ctrl_lvl <- uniq_grps[[1L]]
    case_lvl <- uniq_grps[[2L]]
  }
}

test_choice <- tolower(opts$test)
if (test_choice == "auto") {
  if (length(covs) > 0L) {
    test_choice <- "limma"
  } else if (is_two_group) {
    test_choice <- "welch"
  } else {
    test_choice <- "kruskal"
  }
}
if (length(covs) > 0L && test_choice != "limma") {
  info("Covariates supplied; switching to limma linear model.")
  test_choice <- "limma"
}

n_feat <- nrow(mat)
out_df <- data.frame(
  feature_id = ft$feature_ids,
  mz = ft$mz,
  rt = ft$rt,
  stringsAsFactors = FALSE
)
if ("name" %in% colnames(ft$annot_df)) out_df$name <- ft$annot_df$name

log_scale_factor <- if (isTRUE(opts$logged)) log(opts$log_base) / log(2) else 1.0

if (is_two_group) {
  idx_case <- which(groups == case_lvl)
  idx_ctrl <- which(groups == ctrl_lvl)
  if (length(idx_case) < 2L || length(idx_ctrl) < 2L) {
    fail(sprintf("Each group needs >= 2 samples (%s=%d, %s=%d).", case_lvl, length(idx_case), ctrl_lvl, length(idx_ctrl)))
  }

  mean_case <- apply(mat[, idx_case, drop = FALSE], 1L, mean, na.rm = TRUE)
  mean_ctrl <- apply(mat[, idx_ctrl, drop = FALSE], 1L, mean, na.rm = TRUE)
  if (isTRUE(opts$logged)) {
    log2fc <- (mean_case - mean_ctrl) * log_scale_factor
  } else {
    pos_all <- mat[is.finite(mat) & mat > 0]
    eps <- if (length(pos_all) > 0L) min(pos_all) * 0.5 else 1e-6
    log2fc <- log2((pmax(mean_case, 0) + eps) / (pmax(mean_ctrl, 0) + eps))
  }

  stat_vec <- rep(NA_real_, n_feat)
  pval_vec <- rep(NA_real_, n_feat)

  if (test_choice == "limma") {
    if (!requireNamespace("limma", quietly = TRUE)) fail("Bioconductor package 'limma' is required for --test limma.")
    design_df <- data.frame(
      .grp = factor(groups, levels = c(ctrl_lvl, case_lvl)),
      stringsAsFactors = FALSE
    )
    rhs <- c(".grp")
    if (has_pair) {
      design_df$.pair <- factor(as.character(mdf[[opts$pair_col]]))
      rhs <- c(rhs, ".pair")
    }
    for (cv in covs) {
      v <- mdf[[cv]]
      num_v <- suppressWarnings(as.numeric(v))
      if (all(is.finite(num_v)) && length(unique(num_v)) > 2L) {
        design_df[[cv]] <- num_v
      } else {
        design_df[[cv]] <- factor(as.character(v))
      }
      rhs <- c(rhs, paste0("`", cv, "`"))
    }
    form <- stats::as.formula(paste("~", paste(rhs, collapse = " + ")))
    design <- stats::model.matrix(form, data = design_df)
    if (qr(design)$rank < ncol(design)) {
      fail("Design matrix is rank-deficient (collinear group/pair/covariates). Check metadata design.")
    }
    mat_use <- if (isTRUE(opts$logged)) mat else log2(pmax(mat, 0) + 1e-6)
    fit <- limma::eBayes(limma::lmFit(mat_use, design))
    coef_name <- paste0(".grp", case_lvl)
    tt <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    log2fc <- tt$logFC * (if (isTRUE(opts$logged)) log_scale_factor else 1.0)
    stat_vec <- tt$t
    pval_vec <- tt$P.Value
  } else if (test_choice %in% c("welch", "wilcox")) {
    if (has_pair) {
      pair_ids <- as.character(mdf[[opts$pair_col]])
      shared_pairs <- intersect(pair_ids[idx_case], pair_ids[idx_ctrl])
      if (length(shared_pairs) < 2L) {
        fail(sprintf("Paired test requires >= 2 complete pairs in '%s', found %d.", opts$pair_col, length(shared_pairs)))
      }
      p_case <- match(shared_pairs, pair_ids[idx_case])
      p_ctrl <- match(shared_pairs, pair_ids[idx_ctrl])
      xc_mat <- mat[, idx_case[p_case], drop = FALSE]
      xr_mat <- mat[, idx_ctrl[p_ctrl], drop = FALSE]
      for (i in seq_len(n_feat)) {
        a <- as.numeric(xc_mat[i, ])
        b <- as.numeric(xr_mat[i, ])
        ok <- is.finite(a) & is.finite(b)
        if (sum(ok) < 2L) next
        if (test_choice == "welch") {
          tt <- tryCatch(stats::t.test(a[ok], b[ok], paired = TRUE), error = function(e) NULL)
        } else {
          tt <- tryCatch(suppressWarnings(stats::wilcox.test(a[ok], b[ok], paired = TRUE)), error = function(e) NULL)
        }
        if (!is.null(tt)) {
          stat_vec[[i]] <- as.numeric(tt$statistic)
          pval_vec[[i]] <- as.numeric(tt$p.value)
        }
      }
    } else {
      for (i in seq_len(n_feat)) {
        a <- as.numeric(mat[i, idx_case])
        b <- as.numeric(mat[i, idx_ctrl])
        a <- a[is.finite(a)]
        b <- b[is.finite(b)]
        if (length(a) < 2L || length(b) < 2L) next
        if (test_choice == "welch") {
          tt <- tryCatch(stats::t.test(a, b, var.equal = FALSE), error = function(e) NULL)
        } else {
          tt <- tryCatch(suppressWarnings(stats::wilcox.test(a, b)), error = function(e) NULL)
        }
        if (!is.null(tt)) {
          stat_vec[[i]] <- as.numeric(tt$statistic)
          pval_vec[[i]] <- as.numeric(tt$p.value)
        }
      }
    }
  } else {
    fail(sprintf("Unsupported 2-group test '%s' (use auto, welch, wilcox, or limma).", opts$test))
  }

  out_df$mean_case <- round(mean_case, 5)
  out_df$mean_control <- round(mean_ctrl, 5)
  out_df$log2fc <- round(log2fc, 5)
  out_df$stat <- round(stat_vec, 5)
  out_df$pvalue <- pval_vec
  out_df$padj <- bh_fdr(pval_vec)
  out_df$direction <- ifelse(
    !is.na(out_df$padj) & out_df$padj <= opts$fdr & abs(out_df$log2fc) >= opts$lfc_cutoff,
    ifelse(out_df$log2fc > 0, "up", "down"),
    "ns"
  )
} else {
  # Multi-group (>= 3 groups)
  stat_vec <- rep(NA_real_, n_feat)
  pval_vec <- rep(NA_real_, n_feat)
  gfac <- factor(groups)
  if (test_choice == "limma") {
    if (!requireNamespace("limma", quietly = TRUE)) fail("Bioconductor package 'limma' is required.")
    design_df <- data.frame(.grp = gfac, stringsAsFactors = FALSE)
    rhs <- c(".grp")
    if (has_pair) {
      design_df$.pair <- factor(as.character(mdf[[opts$pair_col]]))
      rhs <- c(rhs, ".pair")
    }
    for (cv in covs) {
      v <- mdf[[cv]]
      num_v <- suppressWarnings(as.numeric(v))
      if (all(is.finite(num_v)) && length(unique(num_v)) > 2L) {
        design_df[[cv]] <- num_v
      } else {
        design_df[[cv]] <- factor(as.character(v))
      }
      rhs <- c(rhs, paste0("`", cv, "`"))
    }
    design <- stats::model.matrix(stats::as.formula(paste("~", paste(rhs, collapse = " + "))), data = design_df)
    if (qr(design)$rank < ncol(design)) {
      fail("Multi-group design matrix is rank-deficient (collinear group/pair/covariates). Check metadata design.")
    }
    mat_use <- if (isTRUE(opts$logged)) mat else log2(pmax(mat, 0) + 1e-6)
    fit <- limma::eBayes(limma::lmFit(mat_use, design))
    grp_coefs <- grep("^\\.grp", colnames(design))
    tt <- limma::topTable(fit, coef = grp_coefs, number = Inf, sort.by = "none")
    stat_vec <- tt$F
    pval_vec <- tt$P.Value
  } else {
    for (i in seq_len(n_feat)) {
      v <- as.numeric(mat[i, ])
      ok <- is.finite(v)
      if (length(unique(gfac[ok])) < 2L) next
      if (test_choice %in% c("anova", "welch")) {
        tt <- tryCatch(stats::oneway.test(v[ok] ~ gfac[ok]), error = function(e) NULL)
      } else {
        tt <- tryCatch(stats::kruskal.test(v[ok] ~ gfac[ok]), error = function(e) NULL)
      }
      if (!is.null(tt)) {
        stat_vec[[i]] <- as.numeric(tt$statistic)
        pval_vec[[i]] <- as.numeric(tt$p.value)
      }
    }
  }
  out_df$stat <- round(stat_vec, 5)
  out_df$pvalue <- pval_vec
  out_df$padj <- bh_fdr(pval_vec)
  out_df$significant <- !is.na(out_df$padj) & out_df$padj <= opts$fdr
}

ord <- order(ifelse(is.na(out_df$padj), 1, out_df$padj), ifelse(is.na(out_df$pvalue), 1, out_df$pvalue))
out_df <- out_df[ord, , drop = FALSE]
rownames(out_df) <- NULL

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
res_path <- file.path(opts$output_dir, "univariate_results.tsv")
write_tsv_utf8(out_df, res_path)

artifacts <- list(
  univariate_table = write_artifact(
    res_path, tool = "mb_univariate", title = "Univariate differential abundance table",
    inputs = c(opts$input, opts$metadata),
    parameters = list(test = test_choice, logged = opts$logged, fdr = opts$fdr, lfc_cutoff = opts$lfc_cutoff,
                      case = case_lvl, control = ctrl_lvl, pair_col = opts$pair_col, covariates = covs),
    shape = list(rows = nrow(out_df), cols = ncol(out_df)),
    scientific_context = list(tableKind = "de_stats", contrast = if (is_two_group) paste0(case_lvl, "_vs_", ctrl_lvl) else "multi_group")
  )
)

if (is_two_group) {
  vdf <- out_df[is.finite(out_df$log2fc) & is.finite(out_df$pvalue), , drop = FALSE]
  vdf$neg_log10_p <- -log10(pmax(vdf$pvalue, 1e-300))
  vol_path <- file.path(opts$output_dir, "volcano_plot.png")
  p_vol <- ggplot(vdf, aes(x = log2fc, y = neg_log10_p, colour = direction)) +
    geom_point(alpha = 0.78, size = 1.9) +
    geom_vline(xintercept = c(-opts$lfc_cutoff, opts$lfc_cutoff), linetype = "dashed", colour = "#64748b") +
    scale_colour_manual(values = PHI_DE_COLORS) +
    labs(
      title = sprintf("Volcano Plot: %s vs %s (%s)", case_lvl, ctrl_lvl, test_choice),
      subtitle = sprintf("Up: %d | Down: %d (FDR <= %.2f, |log2FC| >= %.2f)",
                         sum(out_df$direction == "up"), sum(out_df$direction == "down"), opts$fdr, opts$lfc_cutoff),
      x = "log2 Fold Change", y = "-log10(p-value)", colour = "Direction"
    ) +
    theme_phi(base_size = 11)
  save_ggplot(p_vol, vol_path, width = 7.2, height = 5.4)
  artifacts$volcano_plot <- write_artifact(vol_path, tool = "mb_univariate", title = "Metabolomics volcano plot", inputs = opts$input)
}

emit(list(
  tool = "mb_univariate",
  test = test_choice,
  paired = has_pair,
  covariates = covs,
  is_two_group = is_two_group,
  contrast = if (is_two_group) paste0(case_lvl, "_vs_", ctrl_lvl) else "multi_group",
  logged = opts$logged,
  n_features = as.integer(nrow(out_df)),
  n_significant_fdr = as.integer(sum(!is.na(out_df$padj) & out_df$padj <= opts$fdr)),
  n_up = if (is_two_group) as.integer(sum(out_df$direction == "up")) else NULL,
  n_down = if (is_two_group) as.integer(sum(out_df$direction == "down")) else NULL,
  artifacts = artifacts
))
