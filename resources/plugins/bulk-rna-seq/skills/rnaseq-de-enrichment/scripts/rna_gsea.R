#!/usr/bin/env Rscript
# rna_gsea: Pre-ranked Gene Set Enrichment Analysis via Bioconductor fgsea::fgseaMultilevel()
# (fast exact multilevel p-values, ES, NES, BH FDR, leading-edge genes, and running-sum curves).

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(fgsea)
  library(ggplot2)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--de_table", dest = "de_table", type = "character", required = TRUE, help = "Full unfiltered DE table."),
    list(flag = "--gmt", dest = "gmt", type = "character", required = TRUE, help = "GMT gene-set file."),
    list(flag = "--rank_by", dest = "rank_by", type = "character", default = "stat", help = "stat | log2fc"),
    list(flag = "--weight", dest = "weight", type = "double", default = 1.0, help = "GSEA weighting exponent (gseaParam)."),
    list(flag = "--min_set_size", dest = "min_set_size", type = "integer", default = 5L, help = "Min gene-set size."),
    list(flag = "--max_set_size", dest = "max_set_size", type = "integer", default = 500L, help = "Max gene-set size."),
    list(flag = "--permutations", dest = "permutations", type = "integer", default = 1000L, help = "Sample size for fgseaMultilevel (nPermSimple)."),
    list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05, help = "BH FDR threshold."),
    list(flag = "--seed", dest = "seed", type = "integer", default = 12345L, help = "Random seed."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Pre-ranked GSEA via Bioconductor fgsea::fgseaMultilevel()."
)

de <- read_de_table(opts$de_table)
if (!(opts$rank_by %in% colnames(de))) fail(sprintf("Rank column '%s' not found in DE table.", opts$rank_by))
de <- de[is.finite(de[[opts$rank_by]]), , drop = FALSE]
if (nrow(de) < 20L) fail(sprintf("GSEA requires at least 20 ranked genes (got %d).", nrow(de)))

# Deterministic tie-breaking & sort descending
ord <- order(-de[[opts$rank_by]], de$gene)
de <- de[ord, , drop = FALSE]
ranks <- stats::setNames(as.numeric(de[[opts$rank_by]]), de$gene)

gene_sets <- read_gmt(opts$gmt)

set.seed(as.integer(opts$seed))
fg <- suppressWarnings(suppressMessages(fgsea::fgseaMultilevel(
  pathways = gene_sets,
  stats = ranks,
  minSize = as.integer(opts$min_set_size),
  maxSize = as.integer(opts$max_set_size),
  gseaParam = as.numeric(opts$weight),
  nPermSimple = max(1000L, as.integer(opts$permutations)),
  eps = 0
)))

if (is.null(fg) || nrow(fg) == 0L) {
  fail(sprintf("No GMT gene sets matched between %d and %d genes.", opts$min_set_size, opts$max_set_size))
}

le_str <- vapply(fg$leadingEdge, function(x) paste(as.character(x), collapse = ";"), character(1L))
le_cnt <- vapply(fg$leadingEdge, length, integer(1L))

res_df <- data.frame(
  gene_set = as.character(fg$pathway),
  set_size = as.integer(fg$size),
  es = round(as.numeric(fg$ES), 4L),
  nes = round(as.numeric(fg$NES), 4L),
  p_value = as.numeric(fg$pval),
  q_value = as.numeric(fg$padj),
  significant = !is.na(fg$padj) & as.numeric(fg$padj) <= opts$fdr,
  n_leading_edge = le_cnt,
  leading_edge_genes = le_str,
  stringsAsFactors = FALSE
)
res_df <- res_df[order(ifelse(is.na(res_df$q_value), 1, res_df$q_value), res_df$p_value, -abs(res_df$nes)), , drop = FALSE]
rownames(res_df) <- NULL

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "gsea-results.tsv")
write_tsv_utf8(res_df, tsv_path)

# Multi-pathway running ES curve using fgsea::plotEnrichmentData
valid_sets <- res_df$gene_set[is.finite(res_df$nes)]
top_sets <- utils::head(if (length(valid_sets) > 0L) valid_sets else res_df$gene_set, 4L)
curve_dfs <- lapply(top_sets, function(gs) {
  ed <- fgsea::plotEnrichmentData(pathway = gene_sets[[gs]], stats = ranks, gseaParam = as.numeric(opts$weight))
  row_info <- res_df[res_df$gene_set == gs, , drop = FALSE][1L, ]
  nes_str <- if (is.finite(row_info$nes)) sprintf("%.2f", row_info$nes) else "NA"
  q_str <- if (is.finite(row_info$q_value)) sprintf("%.2g", row_info$q_value) else "NA"
  lbl <- sprintf("%s (NES=%s, q=%s)", substr(gs, 1L, 32L), nes_str, q_str)
  df_c <- as.data.frame(ed$curve)
  df_c$pathway <- lbl
  df_c
})
curve_all <- do.call(rbind, curve_dfs)

fig_path <- file.path(outdir, "gsea-curves.png")
p_gsea <- ggplot2::ggplot(curve_all, ggplot2::aes(x = rank, y = ES, colour = pathway)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#475569") +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::scale_colour_manual(values = phi_palette(length(unique(curve_all$pathway)), "Prism")) +
  ggplot2::labs(
    title = "Pre-ranked GSEA Running Enrichment Curves (fgseaMultilevel)",
    x = sprintf("Gene Rank (sorted by %s)", opts$rank_by),
    y = "Running Enrichment Score (ES)",
    color = "Pathway"
  ) +
  theme_phi() +
  ggplot2::theme(legend.position = "bottom", legend.direction = "vertical")
save_ggplot(p_gsea, fig_path, width = 8.2, height = 5.6)

inputs_used <- c(opts$de_table, opts$gmt)
params_used <- list(rank_by = opts$rank_by, weight = opts$weight, permutations = opts$permutations, fdr = opts$fdr, seed = opts$seed, engine = "fgsea::fgseaMultilevel")
artifacts <- list(
  write_artifact(tsv_path, "rna_gsea", "Pre-ranked GSEA enrichment table (fgsea)", inputs = inputs_used, parameters = params_used, shape = dim(res_df)),
  write_artifact(fig_path, "rna_gsea", "Pre-ranked GSEA running-sum curves", inputs = inputs_used, parameters = params_used)
)

emit(list(
  tool = "rna_gsea",
  engine = "fgsea::fgseaMultilevel",
  n_genes_ranked = as.integer(length(ranks)),
  rank_by = opts$rank_by,
  n_sets_tested = as.integer(nrow(res_df)),
  n_significant = as.integer(sum(res_df$significant)),
  top_pathways = utils::head(res_df[, setdiff(colnames(res_df), "leading_edge_genes"), drop = FALSE], 10L),
  outputs = list(table = tsv_path, curves_figure = fig_path),
  artifacts = artifacts,
  caveat = "Pre-ranked gene-set permutation (fgseaMultilevel) assumes gene independence; interpret alongside sample-level GSVA for large cohorts."
))
