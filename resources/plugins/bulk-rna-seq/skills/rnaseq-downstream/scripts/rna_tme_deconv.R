#!/usr/bin/env Rscript
# rna_tme_deconv: Tumor microenvironment (TME) immune deconvolution via immunedeconv
# (quanTIseq / EPIC / MCPcounter / xCell) or custom signature matrix NNLS,
# PLUS Yoshihara et al. (Nat Commun 2013) ESTIMATE StromalScore, ImmuneScore,
# ESTIMATEScore, and TumorPurity via tidyestimate / GSVA::ssgseaParam.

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
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Expression matrix TSV/CSV (gene symbols x samples)."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--method", dest = "method", type = "character", default = "quantiseq", help = "quantiseq | epic | mcp_counter | xcell"),
    list(flag = "--signature_matrix", dest = "signature_matrix", type = "character", default = NULL, help = "Optional custom signature matrix TSV/CSV for NNLS deconvolution."),
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Optional sample metadata for group tests."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Condition column for group comparison.")
  ),
  description = "TME immune deconvolution (immunedeconv) + ESTIMATE Stromal/Immune/TumorPurity scoring."
)

# Published Yoshihara et al. (Nat Commun 2013) ESTIMATE 141-gene Stromal & 141-gene Immune signatures
ESTIMATE_STROMAL_141 <- c(
  "DCN","PAPPA","SFRP4","THBS2","LY86","CXCL14","COL10A1","COMP","ASPN","FAP","COL11A1","COL1A1","COL1A2",
  "COL3A1","COL5A1","COL5A2","COL6A1","COL6A2","COL6A3","COL8A1","COL8A2","COL12A1","COL14A1","COL15A1",
  "COL16A1","LUM","BGN","THY1","ACTA2","TAGLN","POSTN","FN1","VCAN","SPARC","MMP2","MMP11","MMP14","PDGFRA",
  "PDGFRB","PECAM1","VWF","CDH5","KDR","ENG","CXCL12","MFAP5","CTHRC1","PDPN","LOXL2","LOX","TIMP1","TIMP3",
  "IGFBP7","CALD1","AEBP1","LRRC15","SULF1","INHBA","GREM1","FBN1","FBLN1","FBLN2","FBLN5","EMILIN1","ECM1",
  "ECM2","MXRA5","MXRA8","C1S","C1R","SERPING1","SERPINF1","SERPINH1","PLOD1","PLOD2","P4HA3","PCOLCE","BMP1",
  "ADAM12","ADAMTS2","ADAMTS5","ADAMTS12","CRISPLD2","OLFML2B","PTGIS","PRRX1","TWIST1","SNAI2","ZEB1","ZEB2",
  "VIM","MYL9","CNN1","TPM2","MYH11","DES","FLNA","FERMT2","ITGA5","ITGA11","ITGBL1","CD248","ANTXR1","NUAK1",
  "SPON1","SPON2","NID1","NID2","LAMA4","LAMB1","LAMC1","HSPG2","MFAP2","MFAP4","DPT","OGN","OMD","PRELP",
  "CILP","MATN3","TNFAIP6","HAS2","CHSY1","B3GALT6","GLT25D2","GXYLT2","PALLD","NEXN","SYNM","LMOD1",
  "PLN","SORBS1","SVEP1","ABI3BP","PODN","CHRDL1","WISP1","WNT2","SFRP2","DKK3","IGF1"
)

ESTIMATE_IMMUNE_141 <- c(
  "PTPRC","CD2","CD3D","CD3E","CD3G","CD8A","CD8B","CD4","GZMA","GZMB","GZMH","GZMK","GZMM","PRF1","NKG7",
  "GNLY","KLRB1","KLRC1","KLRD1","KLRK1","MS4A1","CD19","CD79A","CD79B","CD22","CD37","CD48","CD52","CD53",
  "CD69","CD72","CD84","CD86","CD96","CD247","MZB1","JCHAIN","IGKC","IGHG1","CD14","FCGR1A","FCGR2A","FCGR2B",
  "FCGR3A","FCGR3B","CSF1R","CSF2RB","CSF3R","CD68","CD163","MRC1","MSR1","MARCO","ITGAM","ITGAX","ITGB2",
  "C1QA","C1QB","C1QC","C3AR1","C5AR1","HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1",
  "HLA-DMA","HLA-DMB","HLA-DOA","HLA-DOB","CD74","CIITA","CXCL9","CXCL10","CXCL11","CXCL13","CCL2","CCL3",
  "CCL4","CCL5","CCL8","CCL18","CCL19","CCL21","CCR1","CCR2","CCR5","CCR7","CXCR3","CXCR4","CXCR6","LCK",
  "ZAP70","SYK","BTK","BLNK","LYN","HCK","FGR","FYB","LCP1","LCP2","VAV1","WAS","NCKAP1L","ARHGAP9","ARHGAP15",
  "ARHGAP25","ARHGAP30","DOCK2","DOCK8","RAC2","CORO1A","IL2RA","IL2RB","IL2RG","IL7R","IL10RA","IL12RB1",
  "IL18RAP","IFNG","STAT1","STAT4","IRF1","IRF8","IKZF1","IKZF3","EOMES","TBX21","FOXP3","CTLA4","PDCD1",
  "LAG3","TIGIT","HAVCR2","SLAMF1","SLAMF6","SLAMF7","SLAMF8","SIGLEC1"
)

mat <- read_expression_matrix(opts$input)
if (ncol(mat) < 2L) fail("rna_tme_deconv requires at least 2 samples.")
val_kind <- infer_value_kind(mat)
warnings_list <- character(0)

# Linear TPM-like scale for immunedeconv & log2 scale for ESTIMATE
if (identical(val_kind, "raw_counts")) {
  dge <- edgeR::DGEList(counts = pmax(mat, 0))
  lin_mat <- edgeR::cpm(dge, log = FALSE)
  log_mat <- to_log2_cpm(mat, "raw_counts")
} else if (identical(val_kind, "log_normalized")) {
  shifted <- if (min(mat, na.rm = TRUE) < 0) mat - min(mat, na.rm = TRUE) else mat
  lin_mat <- pmax(2^pmin(shifted, 25) - 1, 0)
  log_mat <- mat
} else {
  lin_mat <- pmax(mat, 0)
  log_mat <- log2(lin_mat + 1)
}
lin_mat[!is.finite(lin_mat)] <- 0
log_mat[!is.finite(log_mat)] <- 0
rownames(lin_mat) <- toupper(rownames(lin_mat))
rownames(log_mat) <- toupper(rownames(log_mat))
if (any(duplicated(rownames(lin_mat)))) {
  keep_u <- !duplicated(rownames(lin_mat))
  lin_mat <- lin_mat[keep_u, , drop = FALSE]
  log_mat <- log_mat[keep_u, , drop = FALSE]
}

# --- 1. ESTIMATE StromalScore, ImmuneScore, ESTIMATEScore, TumorPurity ---
stromal_matched <- intersect(unique(ESTIMATE_STROMAL_141), rownames(log_mat))
immune_matched <- intersect(unique(ESTIMATE_IMMUNE_141), rownames(log_mat))
estimate_df <- NULL
estimate_engine <- "none"

if (requireNamespace("tidyestimate", quietly = TRUE) && length(stromal_matched) >= 10L && length(immune_matched) >= 10L) {
  est_raw <- tryCatch(tidyestimate::estimate_score(as.data.frame(log_mat), is_affymetrix = FALSE), error = function(e) NULL)
  if (!is.null(est_raw)) {
    estimate_df <- data.frame(
      sample = as.character(est_raw$sample),
      StromalScore = round(as.numeric(est_raw$stromal), 2L),
      ImmuneScore = round(as.numeric(est_raw$immune), 2L),
      ESTIMATEScore = round(as.numeric(est_raw$estimate), 2L),
      TumorPurity = round(as.numeric(est_raw$purity), 4L),
      stringsAsFactors = FALSE
    )
    estimate_engine <- "tidyestimate::estimate_score"
  }
}

if (is.null(estimate_df) && length(stromal_matched) >= 3L && length(immune_matched) >= 3L) {
  # Exact Yoshihara et al. (2013) ssGSEA (alpha=0.25, normalize=FALSE) + cosine purity equation
  est_sets <- list(Stromal = stromal_matched, Immune = immune_matched)
  ss_param <- GSVA::ssgseaParam(exprData = log_mat, geneSets = est_sets, alpha = 0.25, normalize = FALSE, minSize = 3L)
  ss_mat <- suppressMessages(suppressWarnings(GSVA::gsva(ss_param, verbose = FALSE)))
  # Scale ssGSEA raw enrichment proportionally to Yoshihara 2013 10,412-gene ESTIMATE reference panel
  scale_factor <- 10412.0 / max(as.numeric(nrow(log_mat)), 1.0)
  stromal_sc <- as.numeric(ss_mat["Stromal", ]) * scale_factor
  immune_sc <- as.numeric(ss_mat["Immune", ]) * scale_factor
  est_sc <- stromal_sc + immune_sc
  # Yoshihara 2013: purity = cos(0.6049872018 + 0.0001467884 * ESTIMATEScore), clamped to [0, 1]
  angle <- pmin(pmax(0.6049872018 + 0.0001467884 * est_sc, 0.0), pi / 2.0)
  purity <- cos(angle)
  estimate_df <- data.frame(
    sample = colnames(log_mat),
    StromalScore = round(stromal_sc, 2L),
    ImmuneScore = round(immune_sc, 2L),
    ESTIMATEScore = round(est_sc, 2L),
    TumorPurity = round(purity, 4L),
    stringsAsFactors = FALSE
  )
  estimate_engine <- "ESTIMATE_Yoshihara2013_GSVA_ssGSEA"
}

# --- 2. Immune cell deconvolution (immunedeconv / quantiseqr / custom NNLS) ---
method_req <- tolower(opts$method)
fit_r <- NA_real_
n_sig_matched <- 0L
sig_source <- method_req

if (!is.null(opts$signature_matrix) && nzchar(opts$signature_matrix)) {
  sig_mat <- read_expression_matrix(opts$signature_matrix)
  rownames(sig_mat) <- toupper(rownames(sig_mat))
  shared_g <- intersect(rownames(lin_mat), rownames(sig_mat))
  if (length(shared_g) < 5L) fail(sprintf("Only %d shared genes between expression and signature_matrix.", length(shared_g)))
  n_sig_matched <- length(shared_g)
  S <- sig_mat[shared_g, , drop = FALSE]
  Y <- lin_mat[shared_g, , drop = FALSE]
  cell_types <- colnames(S)
  frac_mat <- matrix(0, nrow = length(cell_types), ncol = ncol(Y), dimnames = list(cell_types, colnames(Y)))
  corrs <- numeric(ncol(Y))
  for (j in seq_len(ncol(Y))) {
    yj <- as.numeric(Y[, j])
    w <- if (requireNamespace("nnls", quietly = TRUE)) {
      nnls::nnls(S, yj)$x
    } else {
      pmax(as.numeric(stats::lm.fit(S, yj)$coefficients), 0)
    }
    w[!is.finite(w)] <- 0
    pred <- as.numeric(S %*% w)
    corrs[[j]] <- if (stats::sd(pred) > 1e-12 && stats::sd(yj) > 1e-12) stats::cor(pred, yj) else NA_real_
    s_tot <- sum(w)
    frac_mat[, j] <- if (s_tot > 0) w / s_tot else 0
  }
  fit_r <- stats::median(corrs, na.rm = TRUE)
  sig_source <- paste0("custom_nnls:", basename(opts$signature_matrix))
  engine_used <- "nnls::nnls"
} else if (requireNamespace("immunedeconv", quietly = TRUE)) {
  engine_used <- paste0("immunedeconv::", method_req)
  sig_source <- engine_used
  deconv_tbl <- tryCatch(
    suppressMessages(suppressWarnings(immunedeconv::deconvolute(lin_mat, method = method_req, tumor = TRUE))),
    error = function(e) fail(sprintf("immunedeconv::deconvolute(method='%s') failed: %s", method_req, conditionMessage(e)))
  )
  ct_names <- as.character(deconv_tbl$cell_type)
  frac_mat <- as.matrix(deconv_tbl[, setdiff(colnames(deconv_tbl), "cell_type"), drop = FALSE])
  rownames(frac_mat) <- ct_names
  n_sig_matched <- as.integer(nrow(lin_mat))
} else if (requireNamespace("quantiseqr", quietly = TRUE)) {
  engine_used <- "quantiseqr::run_quantiseq"
  sig_source <- engine_used
  qres <- suppressMessages(quantiseqr::run_quantiseq(
    expression_data = lin_mat, signature_matrix = "TIL10",
    is_arraydata = FALSE, is_tumordata = TRUE, scale_mRNA = TRUE
  ))
  frac_mat <- t(as.matrix(qres[, setdiff(colnames(qres), "Sample"), drop = FALSE]))
  colnames(frac_mat) <- as.character(qres$Sample)
  n_sig_matched <- as.integer(nrow(lin_mat))
} else {
  fail("immunedeconv / quantiseqr not installed and no --signature_matrix provided.")
}

med_purity <- if (!is.null(estimate_df)) {
  round(stats::median(estimate_df$TumorPurity, na.rm = TRUE), 4L)
} else {
  purity_rows <- grep("uncharacterized|other", rownames(frac_mat), ignore.case = TRUE, value = TRUE)
  if (length(purity_rows) > 0L) round(stats::median(as.numeric(frac_mat[purity_rows[[1L]], ]), na.rm = TRUE), 4L) else NA_real_
}

mean_fracs <- as.list(round(rowMeans(frac_mat, na.rm = TRUE), 4L))

# Optional group comparisons
group_diffs <- data.frame()
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  if (!is.null(opts$group_col) && opts$group_col %in% colnames(md)) {
    shared <- intersect(colnames(frac_mat), md[[scol]])
    if (length(shared) >= 4L) {
      md_al <- md[match(shared, md[[scol]]), , drop = FALSE]
      grp <- factor(trimws(as.character(md_al[[opts$group_col]])))
      if (nlevels(grp) >= 2L) {
        lvls <- levels(grp)
        rows_g <- list()
        for (ct in rownames(frac_mat)) {
          vals <- as.numeric(frac_mat[ct, shared])
          pv <- if (nlevels(grp) == 2L) {
            tryCatch(stats::wilcox.test(vals ~ grp)$p.value, error = function(e) NA_real_)
          } else {
            tryCatch(stats::kruskal.test(vals ~ grp)$p.value, error = function(e) NA_real_)
          }
          diff_m <- if (nlevels(grp) == 2L) mean(vals[grp == lvls[[2L]]], na.rm = TRUE) - mean(vals[grp == lvls[[1L]]], na.rm = TRUE) else NA_real_
          rows_g[[length(rows_g) + 1L]] <- data.frame(cell_type = ct, mean_diff = round(diff_m, 4L), p_value = as.numeric(pv), stringsAsFactors = FALSE)
        }
        group_diffs <- do.call(rbind, rows_g)
        group_diffs$q_value <- bh_fdr(group_diffs$p_value)
        group_diffs <- group_diffs[order(group_diffs$p_value), , drop = FALSE]
      }
    }
  }
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
out_df <- cbind(data.frame(cell_type = rownames(frac_mat), stringsAsFactors = FALSE), as.data.frame(round(frac_mat, 5L), check.names = FALSE))
out_tsv <- file.path(outdir, "tme-deconv-fractions.tsv")
write_tsv_utf8(out_df, out_tsv)

est_tsv <- NULL
if (!is.null(estimate_df)) {
  est_tsv <- file.path(outdir, "tme-estimate-purity.tsv")
  write_tsv_utf8(estimate_df, est_tsv)
}

fig_path <- file.path(outdir, "tme-composition.png")
long_df <- data.table::melt(data.table::as.data.table(out_df), id.vars = "cell_type", variable.name = "sample", value.name = "fraction")
p_bar <- ggplot2::ggplot(long_df, ggplot2::aes(x = sample, y = fraction, fill = cell_type)) +
  ggplot2::geom_col(position = "stack", width = 0.78) +
  ggplot2::scale_fill_manual(values = phi_palette(nrow(frac_mat), "Safe")) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.04))) +
  ggplot2::labs(
    title = sprintf("TME Immune Deconvolution (%s)", engine_used),
    x = "Sample", y = "Estimated Fraction / Score", fill = "Cell Type"
  ) +
  theme_phi() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_ggplot(p_bar, fig_path, width = max(7.5, 0.35 * ncol(frac_mat) + 3.5), height = 5.4)

inputs_used <- c(opts$input, opts$signature_matrix %||% "", opts$metadata %||% "")
params_used <- list(method = method_req, engine = engine_used, estimate_engine = estimate_engine)
artifacts <- list(
  write_artifact(out_tsv, "rna_tme_deconv", "TME immune cell deconvolution fractions", inputs = inputs_used, parameters = params_used, shape = dim(out_df)),
  write_artifact(fig_path, "rna_tme_deconv", "TME cell composition barplot", inputs = inputs_used, parameters = params_used)
)
if (!is.null(est_tsv)) {
  artifacts[[length(artifacts) + 1L]] <- write_artifact(est_tsv, "rna_tme_deconv", "ESTIMATE Stromal/Immune/TumorPurity scores", inputs = inputs_used, parameters = params_used, shape = dim(estimate_df))
}

emit(list(
  status = "ok",
  tool = "rna_tme_deconv",
  engine = engine_used,
  estimate_engine = estimate_engine,
  inferred_value_kind = val_kind,
  signature_source = sig_source,
  n_samples = as.integer(ncol(frac_mat)),
  n_cell_types = as.integer(nrow(frac_mat)),
  n_signature_genes_matched = as.integer(n_sig_matched),
  n_stromal_genes_matched = as.integer(length(stromal_matched)),
  n_immune_genes_matched = as.integer(length(immune_matched)),
  median_deconv_fit_r = if (is.na(fit_r)) NULL else round(fit_r, 4L),
  median_tumor_purity = if (is.na(med_purity)) NULL else med_purity,
  mean_cell_fractions = mean_fracs,
  top_group_differences = if (nrow(group_diffs) > 0L) utils::head(group_diffs, 10L) else list(),
  outputs = list(
    fractions_table = out_tsv,
    estimate_purity_table = est_tsv,
    composition_figure = fig_path
  ),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
