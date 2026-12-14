#!/usr/bin/env Rscript
# rna_nine_quadrant: 9-quadrant multi-omics integration (RNA DE vs Proteomics / ATAC / ChIP /
# Methylation DE) with peak-to-gene aggregation, Fisher concordance test, Spearman/Pearson
# correlation, and labeled ggplot2 + ggrepel 9-quadrant plot.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--rna_de", dest = "rna_de", type = "character", required = TRUE, help = "RNA-seq DE table."),
    list(flag = "--other_de", dest = "other_de", type = "character", required = TRUE, help = "Second omics DE table (proteomics/ATAC/ChIP/methylation)."),
    list(flag = "--other_label", dest = "other_label", type = "character", default = "Protein", help = "Axis label for second modality."),
    list(flag = "--other_gene_col", dest = "other_gene_col", type = "character", default = NULL, help = "Gene column in other_de."),
    list(flag = "--other_lfc_col", dest = "other_lfc_col", type = "character", default = NULL, help = "Effect-size / log2FC column in other_de."),
    list(flag = "--other_padj_col", dest = "other_padj_col", type = "character", default = NULL, help = "Adjusted p-value column in other_de."),
    list(flag = "--other_dist_col", dest = "other_dist_col", type = "character", default = NULL, help = "Optional TSS distance column for nearest_tss peak aggregation."),
    list(flag = "--rna_lfc", dest = "rna_lfc", type = "double", default = 1.0, help = "RNA |log2FC| cutoff."),
    list(flag = "--rna_padj", dest = "rna_padj", type = "double", default = 0.05, help = "RNA padj cutoff."),
    list(flag = "--other_lfc", dest = "other_lfc", type = "double", default = 0.5, help = "Other modality |effect| cutoff."),
    list(flag = "--other_padj", dest = "other_padj", type = "double", default = 0.05, help = "Other modality padj cutoff."),
    list(flag = "--peak_agg", dest = "peak_agg", type = "character", default = "max_abs_lfc", help = "max_abs_lfc | min_padj | nearest_tss | mean"),
    list(flag = "--top_labels", dest = "top_labels", type = "integer", default = 12L, help = "Max gene labels on plot."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "9-quadrant cross-omics integration (RNA DE vs Proteomics/ATAC/ChIP/Methylation)."
)

rna <- read_de_table(opts$rna_de)
other_raw <- read_table_auto(opts$other_de)
oc <- colnames(other_raw)
lc <- tolower(oc)

pick_other <- function(explicit, cands, label, required = TRUE) {
  if (!is.null(explicit) && nzchar(explicit)) {
    if (!(explicit %in% oc)) fail(sprintf("Column '%s' not found in other_de.", explicit))
    return(explicit)
  }
  for (c in cands) {
    idx <- which(lc == tolower(c))
    if (length(idx) > 0L) return(oc[[idx[[1L]]]])
  }
  if (required) fail(sprintf("Could not locate %s column in other_de.", label))
  NULL
}

g_col <- pick_other(opts$other_gene_col, c("gene", "gene_symbol", "symbol", "gene_name", "nearest_gene", "protein", "id"), "gene", required = FALSE) %||% oc[[1L]]
l_col <- pick_other(opts$other_lfc_col, c("log2foldchange", "log2fc", "logfc", "delta_beta", "diff", "fold", "effect"), "log2FC/effect", required = TRUE)
p_col <- pick_other(opts$other_padj_col, c("padj", "fdr", "adj.p.val", "qvalue", "q_value", "pvalue", "pval"), "padj", required = FALSE)
d_col <- pick_other(opts$other_dist_col, c("distancetotss", "distance_to_tss", "dist_tss"), "TSS distance", required = FALSE)

other <- data.frame(
  gene = trimws(as.character(other_raw[[g_col]])),
  other_lfc = suppressWarnings(as.numeric(other_raw[[l_col]])),
  other_padj = if (!is.null(p_col)) suppressWarnings(as.numeric(other_raw[[p_col]])) else rep(0.0, nrow(other_raw)),
  dist = if (!is.null(d_col)) abs(suppressWarnings(as.numeric(other_raw[[d_col]]))) else rep(NA_real_, nrow(other_raw)),
  stringsAsFactors = FALSE
)
other <- other[!is.na(other$gene) & nzchar(other$gene) & is.finite(other$other_lfc), , drop = FALSE]

# Aggregate duplicate features/peaks per gene
if (any(duplicated(other$gene))) {
  if (identical(opts$peak_agg, "mean")) {
    dt <- data.table::as.data.table(other)
    other <- as.data.frame(dt[, .(other_lfc = mean(other_lfc, na.rm = TRUE), other_padj = min(other_padj, na.rm = TRUE)), by = gene])
  } else if (identical(opts$peak_agg, "nearest_tss") && !all(is.na(other$dist))) {
    other <- other[order(other$gene, ifelse(is.na(other$dist), Inf, other$dist), -abs(other$other_lfc)), , drop = FALSE]
    other <- other[!duplicated(other$gene), , drop = FALSE]
  } else if (identical(opts$peak_agg, "min_padj")) {
    other <- other[order(other$gene, ifelse(is.na(other$other_padj), 1, other$other_padj), -abs(other$other_lfc)), , drop = FALSE]
    other <- other[!duplicated(other$gene), , drop = FALSE]
  } else {
    # max_abs_lfc (and legacy alias max_abs)
    other <- other[order(other$gene, -abs(other$other_lfc)), , drop = FALSE]
    other <- other[!duplicated(other$gene), , drop = FALSE]
  }
}

merged <- merge(
  rna[, c("gene", "log2fc", "padj")],
  other[, c("gene", "other_lfc", "other_padj")],
  by = "gene"
)
colnames(merged) <- c("gene", "rna_lfc", "rna_padj", "other_lfc", "other_padj")
if (nrow(merged) < 5L) fail(sprintf("Only %d shared genes between RNA DE and %s DE.", nrow(merged), opts$other_label))

rna_state <- ifelse(!is.na(merged$rna_padj) & merged$rna_padj <= opts$rna_padj & merged$rna_lfc >= opts$rna_lfc, "up",
               ifelse(!is.na(merged$rna_padj) & merged$rna_padj <= opts$rna_padj & merged$rna_lfc <= -opts$rna_lfc, "down", "ns"))
oth_state <- ifelse(!is.na(merged$other_padj) & merged$other_padj <= opts$other_padj & merged$other_lfc >= opts$other_lfc, "up",
               ifelse(!is.na(merged$other_padj) & merged$other_padj <= opts$other_padj & merged$other_lfc <= -opts$other_lfc, "down", "ns"))

merged$quadrant <- paste0("RNA_", rna_state, "__", opts$other_label, "_", oth_state)
merged$concordance <- ifelse(
  (rna_state == "up" & oth_state == "up"), "concordant_up",
  ifelse((rna_state == "down" & oth_state == "down"), "concordant_down",
    ifelse((rna_state == "up" & oth_state == "down") | (rna_state == "down" & oth_state == "up"), "discordant",
      ifelse(rna_state != "ns" | oth_state != "ns", "single_modality", "ns")
    )
  )
)

# Correlation & Fisher exact concordance test
p_cor <- stats::cor.test(merged$rna_lfc, merged$other_lfc, method = "pearson")
s_cor <- stats::cor.test(merged$rna_lfc, merged$other_lfc, method = "spearman", exact = FALSE)
a <- sum(rna_state == "up" & oth_state == "up")
b <- sum(rna_state == "up" & oth_state == "down")
c_ <- sum(rna_state == "down" & oth_state == "up")
d <- sum(rna_state == "down" & oth_state == "down")
ft <- if ((a + b + c_ + d) > 0L) stats::fisher.test(matrix(c(a, b, c_, d), nrow = 2L)) else list(estimate = NA_real_, p.value = NA_real_)

q_counts <- as.list(as.integer(table(merged$concordance)))
names(q_counts) <- names(table(merged$concordance))

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "nine-quadrant.tsv")
write_tsv_utf8(merged, tsv_path)

# 9-quadrant scatter plot (aligned with visualization scatter/quadrant template: shaded bands + palette)
fig_path <- file.path(outdir, "nine-quadrant.png")
merged$mag <- abs(merged$rna_lfc) + abs(merged$other_lfc)
lbl_df <- utils::head(merged[merged$concordance %in% c("concordant_up", "concordant_down", "discordant"), , drop = FALSE][
  order(-merged$mag[merged$concordance %in% c("concordant_up", "concordant_down", "discordant")]), , drop = FALSE
], as.integer(opts$top_labels))

rect_df <- data.frame(
  xmin = c(opts$rna_lfc, -Inf, -Inf, opts$rna_lfc),
  xmax = c(Inf, -opts$rna_lfc, -opts$rna_lfc, Inf),
  ymin = c(opts$other_lfc, -Inf, opts$other_lfc, -Inf),
  ymax = c(Inf, -opts$other_lfc, Inf, -opts$other_lfc),
  fill_grp = c("concordant_up", "concordant_down", "discordant", "discordant")
)

p_q <- ggplot2::ggplot(merged, ggplot2::aes(x = rna_lfc, y = other_lfc, colour = concordance)) +
  ggplot2::geom_rect(
    data = rect_df,
    ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_grp),
    inherit.aes = FALSE, alpha = 0.09, show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(values = PHI_QUADRANT_COLORS) +
  ggplot2::geom_vline(xintercept = c(-opts$rna_lfc, opts$rna_lfc), linetype = "dashed", colour = "#64748B", linewidth = 0.5) +
  ggplot2::geom_hline(yintercept = c(-opts$other_lfc, opts$other_lfc), linetype = "dashed", colour = "#64748B", linewidth = 0.5) +
  ggplot2::geom_point(alpha = 0.8, size = 1.9, stroke = 0) +
  ggplot2::scale_colour_manual(values = PHI_QUADRANT_COLORS) +
  ggrepel::geom_text_repel(data = lbl_df, ggplot2::aes(label = gene), colour = "#000000", size = 2.9, max.overlaps = 15, show.legend = FALSE) +
  ggplot2::labs(
    title = sprintf("9-Quadrant Integration: RNA vs %s", opts$other_label),
    subtitle = sprintf("Pearson r = %.3f | Spearman rho = %.3f", p_cor$estimate, s_cor$estimate),
    x = "RNA log2FC",
    y = sprintf("%s log2FC / Effect", opts$other_label),
    colour = "Class"
  ) + theme_phi()
save_ggplot(p_q, fig_path, width = 7.8, height = 5.8)

inputs_used <- c(opts$rna_de, opts$other_de)
params_used <- list(other_label = opts$other_label, peak_agg = opts$peak_agg, rna_lfc = opts$rna_lfc, other_lfc = opts$other_lfc)
artifacts <- list(
  write_artifact(tsv_path, "rna_nine_quadrant", "9-quadrant multi-omics integration table", inputs = inputs_used, parameters = params_used, shape = dim(merged)),
  write_artifact(fig_path, "rna_nine_quadrant", "9-quadrant cross-omics scatter plot", inputs = inputs_used, parameters = params_used)
)

top_up <- utils::head(merged[merged$concordance == "concordant_up", , drop = FALSE][order(-merged$mag[merged$concordance == "concordant_up"]), , drop = FALSE], 10L)
top_dn <- utils::head(merged[merged$concordance == "concordant_down", , drop = FALSE][order(-merged$mag[merged$concordance == "concordant_down"]), , drop = FALSE], 10L)
top_dc <- utils::head(merged[merged$concordance == "discordant", , drop = FALSE][order(-merged$mag[merged$concordance == "discordant"]), , drop = FALSE], 10L)

emit(list(
  tool = "rna_nine_quadrant",
  other_label = opts$other_label,
  peak_agg = opts$peak_agg,
  thresholds = list(rna_lfc = opts$rna_lfc, rna_padj = opts$rna_padj, other_lfc = opts$other_lfc, other_padj = opts$other_padj),
  n_shared_features = as.integer(nrow(merged)),
  pearson_r = round(as.numeric(p_cor$estimate), 4L),
  pearson_p = as.numeric(p_cor$p.value),
  spearman_rho = round(as.numeric(s_cor$estimate), 4L),
  spearman_p = as.numeric(s_cor$p.value),
  fisher_concordance_or = if (is.na(ft$estimate)) NULL else round(as.numeric(ft$estimate), 4L),
  fisher_concordance_p = if (is.na(ft$p.value)) NULL else as.numeric(ft$p.value),
  quadrant_counts = q_counts,
  top_concordant_up = top_up,
  top_concordant_down = top_dn,
  top_discordant = top_dc,
  outputs = list(table = tsv_path, scatter_figure = fig_path),
  artifacts = artifacts
))
