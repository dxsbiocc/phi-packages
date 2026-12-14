#!/usr/bin/env Rscript
# rna_stemness: Cancer stemness index (mRNAsi) analysis following Malta et al. (Cell 2018):
#   - Mode 1 (--weights): Pre-trained OCLR stemness weight vector (e.g. PCBC pcbc-stemsig.tsv)
#     -> Spearman correlation per sample + [0, 1] min-max scaling (exact Malta et al. mRNAsi).
#   - Mode 2 (--train_expr): Train custom OCLR model via gelnet::gelnet(l1=0, l2=1) on stem-cell
#     reference profiles, export weights, and score target cohort.
#   - Mode 3 (built-in): Canonical pluripotency/ESC stemness signatures (Ben-Porath ES1 /
#     Wong ESC-core / Yamanaka-pluripotency) scored via Bioconductor GSVA::gsva(ssgseaParam).

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(edgeR)
  library(GSVA)
  library(ggplot2)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Expression matrix TSV/CSV (genes x samples)."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--weights", dest = "weights", type = "character", default = NULL, help = "Optional pre-trained OCLR stemness weight TSV/CSV (gene, weight)."),
    list(flag = "--train_expr", dest = "train_expr", type = "character", default = NULL, help = "Optional pluripotent stem-cell reference expression matrix to train OCLR via gelnet."),
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Optional sample metadata TSV/CSV for group comparison."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column in metadata."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Condition column for stemness group comparison.")
  ),
  description = "Tumor stemness index (mRNAsi / OCLR Malta et al. 2018 & pluripotency GSVA/ssGSEA)."
)

# Canonical pluripotency & ESC stemness gene sets (Ben-Porath 2008 / Wong 2008 / Malta 2018)
STEMNESS_SETS <- list(
  ESC_CORE_PLURIPOTENCY = c(
    "POU5F1","SOX2","NANOG","MYC","KLF4","LIN28A","LIN28B","DNMT3B","SALL4","ZFP42","DPPA2","DPPA4",
    "TDGF1","GDF3","UTF1","LEFTY1","LEFTY2","NODAL","TERT","ZIC3","FOXD3","PRDM14","ESRRB","NR0B1",
    "JARID2","EZH2","SUZ12","EED","BMI1","PROM1","EPCAM","ALDH1A1","CD44","LGR5","ABCG2","NES"
  ),
  BENPORATH_ES1_PROLIF = c(
    "AURKA","AURKB","BIRC5","BUB1","BUB1B","CCNA2","CCNB1","CCNB2","CDC20","CDC25A","CDC6","CDK1",
    "CDK2","CENPA","CENPE","CENPF","CHEK1","E2F1","EXO1","FEN1","FOXM1","HELLS","KIF11","KIF23",
    "KIF2C","MAD2L1","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","MELK","MKI67","MYBL2","NCAPG",
    "NDC80","NUF2","NUSAP1","PCNA","PLK1","PRC1","PTTG1","RAD51","RFC4","RRM2","TOP2A","TPX2","TTK","UBE2C"
  )
)

mat <- read_expression_matrix(opts$input)
if (ncol(mat) < 2L) fail("rna_stemness requires at least 2 samples.")
val_kind <- infer_value_kind(mat)
expr_log <- to_log2_cpm(mat, val_kind)
rownames(expr_log) <- toupper(rownames(expr_log))
if (any(duplicated(rownames(expr_log)))) {
  expr_log <- expr_log[!duplicated(rownames(expr_log)), , drop = FALSE]
}

warnings_list <- character(0)
outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

minmax01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || (rng[2] - rng[1]) <= 1e-12) return(rep(0.5, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

weights_tsv_out <- NULL
n_genes_matched <- 0L
method_used <- ""
raw_score <- NULL

if (!is.null(opts$train_expr) && nzchar(opts$train_expr)) {
  if (!requireNamespace("gelnet", quietly = TRUE)) {
    fail("Training a custom OCLR model requires the 'gelnet' R package.")
  }
  tr_mat <- read_expression_matrix(opts$train_expr)
  tr_log <- to_log2_cpm(tr_mat)
  rownames(tr_log) <- toupper(rownames(tr_log))
  common_g <- intersect(rownames(expr_log), rownames(tr_log))
  if (length(common_g) < 20L) fail(sprintf("Only %d shared genes between target and train_expr.", length(common_g)))
  # Malta et al. 2018: mean-center stem cell matrix, train L2 one-class logistic regression
  X_tr <- tr_log[common_g, , drop = FALSE]
  X_tr <- sweep(X_tr, 1L, rowMeans(X_tr, na.rm = TRUE), "-")
  model <- gelnet::gelnet(t(X_tr), NULL, l1 = 0, l2 = 1)
  w <- model$w
  names(w) <- common_g
  weights_df <- data.frame(gene = names(w), weight = as.numeric(w), stringsAsFactors = FALSE)
  weights_tsv_out <- file.path(outdir, "oclr-trained-weights.tsv")
  write_tsv_utf8(weights_df, weights_tsv_out)

  X_tgt <- expr_log[common_g, , drop = FALSE]
  raw_score <- apply(X_tgt, 2L, function(col) stats::cor(col, w, method = "spearman", use = "complete.obs"))
  n_genes_matched <- length(common_g)
  method_used <- "OCLR_gelnet_trained"
} else if (!is.null(opts$weights) && nzchar(opts$weights)) {
  w_df <- read_table_auto(opts$weights)
  if (ncol(w_df) < 2L) fail("Weights file must have at least 2 columns (gene, weight).")
  w_genes <- toupper(trimws(as.character(w_df[[1L]])))
  w_vals <- suppressWarnings(as.numeric(w_df[[2L]]))
  ok <- !is.na(w_genes) & nzchar(w_genes) & is.finite(w_vals)
  w_vec <- stats::setNames(w_vals[ok], w_genes[ok])
  w_vec <- w_vec[!duplicated(names(w_vec))]
  common_g <- intersect(rownames(expr_log), names(w_vec))
  if (length(common_g) < 10L) fail(sprintf("Only %d genes overlapped between expression matrix and OCLR weights.", length(common_g)))
  X_tgt <- expr_log[common_g, , drop = FALSE]
  w_use <- w_vec[common_g]
  raw_score <- apply(X_tgt, 2L, function(col) stats::cor(col, w_use, method = "spearman", use = "complete.obs"))
  n_genes_matched <- length(common_g)
  method_used <- "OCLR_mRNAsi_Malta2018"
} else {
  # Built-in pluripotency ssGSEA via Bioconductor GSVA
  matched_sets <- lapply(STEMNESS_SETS, function(gs) intersect(gs, rownames(expr_log)))
  matched_sets <- Filter(function(x) length(x) >= 3L, matched_sets)
  if (length(matched_sets) == 0L) {
    fail("Fewer than 3 canonical pluripotency stemness genes found in input matrix; pass --weights for custom/non-human species.")
  }
  ss_param <- GSVA::ssgseaParam(exprData = expr_log, geneSets = matched_sets, alpha = 0.25, normalize = TRUE, minSize = 3L)
  ss_mat <- suppressMessages(suppressWarnings(GSVA::gsva(ss_param, verbose = FALSE)))
  raw_score <- colMeans(ss_mat, na.rm = TRUE)
  n_genes_matched <- length(unique(unlist(matched_sets, use.names = FALSE)))
  method_used <- "GSVA_ssGSEA_pluripotency"
  warnings_list <- c(warnings_list, "No external PCBC OCLR --weights supplied; computed pluripotency stemness index via GSVA::ssgseaParam. Pass PCBC pcbc-stemsig.tsv via --weights for exact Malta et al. (2018) mRNAsi.")
}

mrnasi <- minmax01(as.numeric(raw_score))
res_df <- data.frame(
  sample = colnames(expr_log),
  raw_stemness_score = round(as.numeric(raw_score), 5L),
  mRNAsi = round(mrnasi, 5L),
  stringsAsFactors = FALSE
)

# Optional metadata group comparison
group_test <- NULL
has_group <- FALSE
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  if (!is.null(opts$group_col) && opts$group_col %in% colnames(md)) {
    m_idx <- match(res_df$sample, md[[scol]])
    if (any(!is.na(m_idx))) {
      res_df$group <- ifelse(!is.na(m_idx), trimws(as.character(md[[opts$group_col]][m_idx])), "Unmatched")
      has_group <- TRUE
      sub <- res_df[res_df$group != "Unmatched", , drop = FALSE]
      grp <- factor(sub$group)
      if (nlevels(grp) >= 2L && all(table(grp) >= 2L)) {
        pv <- if (nlevels(grp) == 2L) {
          stats::wilcox.test(sub$mRNAsi ~ grp)$p.value
        } else {
          stats::kruskal.test(sub$mRNAsi ~ grp)$p.value
        }
        meds <- tapply(sub$mRNAsi, grp, stats::median, na.rm = TRUE)
        group_test <- list(
          group_col = opts$group_col,
          test = if (nlevels(grp) == 2L) "wilcoxon" else "kruskal_wallis",
          p_value = as.numeric(pv),
          group_medians = as.list(round(as.numeric(meds), 4L))
        )
        names(group_test$group_medians) <- names(meds)
      }
    }
  }
}

tsv_path <- file.path(outdir, "stemness-scores.tsv")
write_tsv_utf8(res_df[order(-res_df$mRNAsi), , drop = FALSE], tsv_path)

# Plot stemness index
fig_path <- file.path(outdir, "stemness-index.png")
if (has_group) {
  p_st <- ggplot2::ggplot(res_df, ggplot2::aes(x = group, y = mRNAsi, fill = group)) +
    ggplot2::geom_boxplot(alpha = 0.82, outlier.shape = NA, width = 0.55) +
    ggplot2::geom_jitter(width = 0.14, size = 2.4, alpha = 0.85, colour = "#0F172A") +
    ggplot2::scale_fill_manual(values = phi_palette(length(unique(res_df$group)), "Prism")) +
    ggplot2::labs(
      title = sprintf("Tumor Stemness Index mRNAsi (%s)%s", method_used,
                      if (!is.null(group_test)) sprintf(" | p=%.2e", group_test$p_value) else ""),
      x = opts$group_col, y = "Stemness Index (mRNAsi, 0-1)"
    ) +
    theme_phi() +
    ggplot2::theme(legend.position = "none")
} else {
  plot_ord <- res_df[order(res_df$mRNAsi), , drop = FALSE]
  plot_ord$sample <- factor(plot_ord$sample, levels = plot_ord$sample)
  p_st <- ggplot2::ggplot(plot_ord, ggplot2::aes(x = sample, y = mRNAsi)) +
    ggplot2::geom_col(fill = "#0EA5E9", alpha = 0.9) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = sprintf("Sample Stemness Index mRNAsi (%s)", method_used),
      x = NULL, y = "Stemness Index (mRNAsi, 0-1)"
    ) + theme_phi()
}
save_ggplot(p_st, fig_path, width = 7.4, height = 5.0)

inputs_used <- c(opts$input, opts$weights %||% "", opts$train_expr %||% "", opts$metadata %||% "")
params_used <- list(method = method_used, n_genes_matched = n_genes_matched)
artifacts <- list(
  write_artifact(tsv_path, "rna_stemness", "Per-sample stemness index (mRNAsi) table", inputs = inputs_used, parameters = params_used, shape = dim(res_df)),
  write_artifact(fig_path, "rna_stemness", "Tumor stemness index (mRNAsi) plot", inputs = inputs_used, parameters = params_used)
)
if (!is.null(weights_tsv_out)) {
  artifacts[[length(artifacts) + 1L]] <- write_artifact(weights_tsv_out, "rna_stemness", "Trained OCLR stemness weights", inputs = inputs_used, parameters = params_used)
}

emit(list(
  status = "ok",
  tool = "rna_stemness",
  method = method_used,
  inferred_value_kind = val_kind,
  n_samples = as.integer(nrow(res_df)),
  n_genes_matched = as.integer(n_genes_matched),
  median_mrnasi = round(stats::median(res_df$mRNAsi, na.rm = TRUE), 4L),
  group_test = group_test,
  outputs = list(
    scores_table = tsv_path,
    figure = fig_path,
    trained_weights = weights_tsv_out
  ),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
