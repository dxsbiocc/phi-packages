#!/usr/bin/env Rscript
# prot_enrichment.R — Offline proteomics pathway enrichment powered by
# clusterProfiler::enricher (strictly against the detected-proteome background universe)
# and fgsea::fgseaMultilevel (pre-ranked GSEA with leading-edge proteins) + NES barplot.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("clusterProfiler")
require_pkg("fgsea")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--de_table", dest = "de_table", type = "character", required = TRUE),
  list(flag = "--gmt", dest = "gmt", type = "character", required = TRUE),
  list(flag = "--mode", dest = "mode", type = "character", default = "both"),
  list(flag = "--direction", dest = "direction", type = "character", default = "both"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05),
  list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0),
  list(flag = "--min_set_size", dest = "min_set_size", type = "integer", default = 5L),
  list(flag = "--max_set_size", dest = "max_set_size", type = "integer", default = 500L),
  list(flag = "--permutations", dest = "permutations", type = "integer", default = 500L),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Detected-proteome ORA (clusterProfiler) and pre-ranked GSEA (fgsea)")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(as.integer(opts$seed))

de <- read_table(opts$de_table)
id_col <- colnames(de)[[1L]]
lfc_col <- intersect(c("log2fc", "logFC", "log2FoldChange"), colnames(de))[[1L]]
fdr_col <- intersect(c("fdr", "adj.P.Val", "padj", "sca.adj.pval"), colnames(de))[[1L]]
stat_col <- intersect(c("t_stat", "t", "sca.t", "stat"), colnames(de))

de$.gene <- trimws(as.character(de[[id_col]]))
de$.lfc <- suppressWarnings(as.numeric(de[[lfc_col]]))
de$.fdr <- suppressWarnings(as.numeric(de[[fdr_col]]))
de$.rank <- if (length(stat_col) > 0L) suppressWarnings(as.numeric(de[[stat_col[[1L]]]])) else de$.lfc
de <- de[nzchar(de$.gene) & is.finite(de$.lfc), , drop = FALSE]
de <- de[!duplicated(de$.gene), , drop = FALSE]

t2g <- clusterProfiler::read.gmt(opts$gmt)
pathways <- split(as.character(t2g$gene), as.character(t2g$term))
universe <- unique(de$.gene)

ora_tsv <- NULL
gsea_tsv <- NULL
figures <- character(0)

if (opts$mode %in% c("both", "ora")) {
  fg <- if (opts$direction == "up") {
    de$.gene[de$.fdr < opts$fdr & de$.lfc >= opts$log2fc]
  } else if (opts$direction == "down") {
    de$.gene[de$.fdr < opts$fdr & de$.lfc <= -opts$log2fc]
  } else {
    de$.gene[de$.fdr < opts$fdr & abs(de$.lfc) >= opts$log2fc]
  }
  if (length(fg) >= 3L) {
    enr <- clusterProfiler::enricher(
      gene = fg, universe = universe, TERM2GENE = t2g,
      minGSSize = as.integer(opts$min_set_size), maxGSSize = as.integer(opts$max_set_size),
      pvalueCutoff = 1, qvalueCutoff = 1
    )
    if (!is.null(enr) && nrow(as.data.frame(enr)) > 0L) {
      ora_df <- as.data.frame(enr)
      ora_tsv <- file.path(opts$output_dir, "ora_results.tsv")
      write_tsv(ora_df, ora_tsv)
    }
  }
}

if (opts$mode %in% c("both", "gsea")) {
  ranks <- stats::setNames(de$.rank, de$.gene)
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  fg_res <- fgsea::fgseaMultilevel(
    pathways = pathways, stats = ranks,
    minSize = as.integer(opts$min_set_size), maxSize = as.integer(opts$max_set_size)
  )
  fg_df <- as.data.frame(fg_res)
  fg_df$leadingEdge <- vapply(fg_df$leadingEdge, function(x) paste(x, collapse = ","), character(1L))
  fg_df <- fg_df[order(fg_df$padj, -abs(fg_df$NES)), , drop = FALSE]
  gsea_tsv <- file.path(opts$output_dir, "gsea_results.tsv")
  write_tsv(fg_df, gsea_tsv)

  top_g <- head(fg_df[is.finite(fg_df$NES), , drop = FALSE], 20L)
  if (nrow(top_g) > 0L) {
    top_g$pathway <- factor(top_g$pathway, levels = rev(top_g$pathway))
    top_g$dir <- ifelse(top_g$NES > 0, "Enriched (Up)", "Depleted (Down)")
    p <- ggplot2::ggplot(top_g, ggplot2::aes(x = NES, y = pathway, fill = dir)) +
      ggplot2::geom_vline(xintercept = 0, color = "#475569") +
      ggplot2::geom_col(width = 0.72) +
      ggplot2::scale_fill_manual(values = c("Enriched (Up)" = "#cc503e", "Depleted (Down)" = "#1d6996")) +
      ggplot2::labs(title = "Proteomics Pre-Ranked GSEA (fgseaMultilevel)", x = "Normalized Enrichment Score (NES)", y = NULL, fill = NULL) +
      theme_phi(base_size = 10) + ggplot2::theme(legend.position = "bottom")
    fig_path <- file.path(opts$output_dir, "enrichment_dotplot.png")
    save_ggplot(p, fig_path, width = 9.0, height = max(4.4, 0.34 * nrow(top_g) + 1.8))
    figures <- c(figures, fig_path)
  }
}

arts <- list()
if (!is.null(ora_tsv)) arts <- c(arts, list(write_artifact(ora_tsv, "prot_enrichment", "Detected-Proteome ORA Results", inputs = c(opts$de_table, opts$gmt))))
if (!is.null(gsea_tsv)) arts <- c(arts, list(write_artifact(gsea_tsv, "prot_enrichment", "Pre-Ranked Proteomics GSEA Results", inputs = c(opts$de_table, opts$gmt))))

emit(list(
  de_table = normalizePath(opts$de_table, mustWork = FALSE),
  gmt = normalizePath(opts$gmt, mustWork = FALSE),
  n_universe = length(universe),
  ora_tsv = if (!is.null(ora_tsv)) normalizePath(ora_tsv, mustWork = FALSE) else NULL,
  gsea_tsv = if (!is.null(gsea_tsv)) normalizePath(gsea_tsv, mustWork = FALSE) else NULL,
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = arts
))
