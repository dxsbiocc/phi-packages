#!/usr/bin/env Rscript
# rna_ora: Over-Representation Analysis (ORA) via Bioconductor clusterProfiler::enricher()
# with explicit background universe, BH FDR, gene ratio, and ggplot2 dotplot.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(clusterProfiler)
  library(ggplot2)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--de_table", dest = "de_table", type = "character", default = NULL, help = "DE table TSV/CSV."),
    list(flag = "--genes", dest = "genes", type = "character", default = NULL, help = "Foreground gene list file (1 gene/line)."),
    list(flag = "--background", dest = "background", type = "character", default = NULL, help = "Background universe gene list file."),
    list(flag = "--gmt", dest = "gmt", type = "character", required = TRUE, help = "GMT gene-set file."),
    list(flag = "--direction", dest = "direction", type = "character", default = "all", help = "all | up | down"),
    list(flag = "--padj", dest = "padj", type = "double", default = 0.05, help = "DE padj cutoff."),
    list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0, help = "DE |log2FC| cutoff."),
    list(flag = "--min_set_size", dest = "min_set_size", type = "integer", default = 5L, help = "Min gene-set size in universe."),
    list(flag = "--max_set_size", dest = "max_set_size", type = "integer", default = 500L, help = "Max gene-set size in universe."),
    list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05, help = "ORA BH FDR significance cutoff."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Over-representation analysis (ORA) using clusterProfiler::enricher()."
)

read_gene_list <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE, encoding = "UTF-8"))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  unique(vapply(strsplit(lines, "[,\t ]+"), `[`, character(1L), 1L))
}

if (!is.null(opts$de_table) && nzchar(opts$de_table)) {
  de <- read_de_table(opts$de_table)
  universe <- unique(de$gene)
  sig <- !is.na(de$padj) & de$padj <= opts$padj & abs(de$log2fc) >= opts$log2fc
  if (identical(opts$direction, "up")) {
    fg <- unique(de$gene[sig & de$log2fc > 0])
  } else if (identical(opts$direction, "down")) {
    fg <- unique(de$gene[sig & de$log2fc < 0])
  } else {
    fg <- unique(de$gene[sig])
  }
} else if (!is.null(opts$genes) && nzchar(opts$genes)) {
  fg <- read_gene_list(opts$genes)
  if (!is.null(opts$background) && nzchar(opts$background)) {
    universe <- unique(c(read_gene_list(opts$background), fg))
  } else {
    fail("When using --genes without --de_table, provide explicit --background universe.")
  }
} else {
  fail("Provide either --de_table or --genes + --background.")
}

if (length(fg) < 2L) fail(sprintf("Foreground gene list has fewer than 2 genes (%d).", length(fg)))
if (length(universe) < 10L) fail(sprintf("Background universe has fewer than 10 genes (%d).", length(universe)))

gene_sets <- read_gmt(opts$gmt)
term2gene <- do.call(rbind, lapply(names(gene_sets), function(nm) {
  data.frame(term = nm, gene = gene_sets[[nm]], stringsAsFactors = FALSE)
}))

ora_res <- suppressMessages(clusterProfiler::enricher(
  gene = fg,
  universe = universe,
  TERM2GENE = term2gene,
  pAdjustMethod = "BH",
  pvalueCutoff = 1.0,
  qvalueCutoff = 1.0,
  minGSSize = as.integer(opts$min_set_size),
  maxGSSize = as.integer(opts$max_set_size)
))

if (is.null(ora_res) || nrow(as.data.frame(ora_res)) == 0L) {
  fail("No GMT gene sets overlapped the foreground/universe within size bounds.")
}

raw_df <- as.data.frame(ora_res, stringsAsFactors = FALSE)
res_df <- data.frame(
  gene_set = as.character(raw_df$ID),
  overlap = as.integer(raw_df$Count),
  gene_ratio = as.character(raw_df$GeneRatio),
  bg_ratio = as.character(raw_df$BgRatio),
  fold_enrichment = round(as.numeric(raw_df$FoldEnrichment %||% (
    (as.numeric(sub("/.*$", "", raw_df$GeneRatio)) / as.numeric(sub("^.*/", "", raw_df$GeneRatio))) /
    (as.numeric(sub("/.*$", "", raw_df$BgRatio)) / as.numeric(sub("^.*/", "", raw_df$BgRatio)))
  )), 4L),
  p_value = as.numeric(raw_df$pvalue),
  q_value = as.numeric(raw_df$p.adjust),
  significant = as.numeric(raw_df$p.adjust) <= opts$fdr,
  genes = gsub("/", ";", as.character(raw_df$geneID), fixed = TRUE),
  stringsAsFactors = FALSE
)
res_df <- res_df[order(res_df$q_value, res_df$p_value, -res_df$overlap), , drop = FALSE]
rownames(res_df) <- NULL

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "ora-results.tsv")
write_tsv_utf8(res_df, tsv_path)

# Dotplot
fig_path <- file.path(outdir, "ora-dotplot.png")
top_plot <- utils::head(res_df, 15L)
top_plot$label <- substr(top_plot$gene_set, 1L, 48L)
top_plot$label <- factor(top_plot$label, levels = rev(unique(top_plot$label)))
top_plot$neg_log10_q <- -log10(pmax(top_plot$q_value, 1e-300))

p_dot <- ggplot2::ggplot(top_plot, ggplot2::aes(x = fold_enrichment, y = label, size = overlap, color = neg_log10_q)) +
  ggplot2::geom_point(alpha = 0.9) +
  ggplot2::scale_color_gradient(low = "#3B82F6", high = "#E11D48") +
  ggplot2::labs(
    title = sprintf("ORA Enrichment (clusterProfiler, %s, n_fg=%d)", opts$direction, length(fg)),
    x = "Fold Enrichment",
    y = NULL,
    size = "Gene Count",
    color = "-log10(BH FDR)"
  ) + theme_phi()
save_ggplot(p_dot, fig_path, width = 8.0, height = max(4.2, 0.35 * nrow(top_plot) + 1.5))

inputs_used <- c(opts$de_table %||% "", opts$genes %||% "", opts$background %||% "", opts$gmt)
params_used <- list(direction = opts$direction, padj = opts$padj, log2fc = opts$log2fc, fdr = opts$fdr, engine = "clusterProfiler::enricher")
artifacts <- list(
  write_artifact(tsv_path, "rna_ora", "ORA enrichment results (clusterProfiler)", inputs = inputs_used, parameters = params_used, shape = dim(res_df)),
  write_artifact(fig_path, "rna_ora", "ORA enrichment dotplot", inputs = inputs_used, parameters = params_used)
)

emit(list(
  tool = "rna_ora",
  engine = "clusterProfiler::enricher",
  direction = opts$direction,
  n_foreground = as.integer(length(fg)),
  n_universe = as.integer(length(universe)),
  n_sets_tested = as.integer(nrow(res_df)),
  n_significant = as.integer(sum(res_df$significant)),
  top_pathways = utils::head(res_df[, setdiff(colnames(res_df), "genes"), drop = FALSE], 10L),
  outputs = list(table = tsv_path, dotplot_figure = fig_path),
  artifacts = artifacts
))
