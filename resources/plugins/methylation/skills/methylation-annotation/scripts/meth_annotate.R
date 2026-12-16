#!/usr/bin/env Rscript
# meth_annotate.R — Genomic & CpG-island annotation of DMRs/DMCs via GenomicRanges +
# rtracklayer::import (GTF/GFF3) + optional GMT over-representation analysis (clusterProfiler).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("GenomicRanges")
require_pkg("IRanges")
require_pkg("rtracklayer")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--gtf", dest = "gtf", type = "character", required = TRUE),
  list(flag = "--cpg_islands", dest = "cpg_islands", type = "character", default = NULL),
  list(flag = "--gmt", dest = "gmt", type = "character", default = NULL),
  list(flag = "--all_tested_table", dest = "all_tested_table", type = "character", default = NULL),
  list(flag = "--promoter_upstream", dest = "promoter_upstream", type = "integer", default = 2000L),
  list(flag = "--promoter_downstream", dest = "promoter_downstream", type = "integer", default = 500L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Annotate DMRs/DMCs to genes, TSS distances, CpG islands, and optional GMT ORA")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
inp_df <- read_table(opts$input)
if (nrow(inp_df) == 0L) fail("Input DMR/DMC table is empty.")

# Normalize coordinates
lc <- tolower(colnames(inp_df))
ch_col <- colnames(inp_df)[which(lc %in% c("chrom", "chr", "chromosome"))[1L]]
st_col <- colnames(inp_df)[which(lc %in% c("start", "pos"))[1L]]
en_col <- colnames(inp_df)[which(lc %in% c("end", "stop"))[1L]]
if (is.na(ch_col) || is.na(st_col)) fail("Input table must contain chrom and start/pos columns.")
if (is.na(en_col)) en_col <- st_col

q_gr <- GenomicRanges::GRanges(
  seqnames = as.character(inp_df[[ch_col]]),
  ranges = IRanges::IRanges(start = as.integer(inp_df[[st_col]]), end = as.integer(inp_df[[en_col]]))
)

# Import GTF/GFF3 genes via rtracklayer
gtf_gr <- rtracklayer::import(opts$gtf)
genes_gr <- gtf_gr[gtf_gr$type == "gene"]
if (length(genes_gr) == 0L) genes_gr <- gtf_gr
gene_sym <- if ("gene_name" %in% colnames(S4Vectors::mcols(genes_gr))) {
  as.character(genes_gr$gene_name)
} else if ("gene_id" %in% colnames(S4Vectors::mcols(genes_gr))) {
  as.character(genes_gr$gene_id)
} else {
  paste0("gene_", seq_along(genes_gr))
}
genes_gr$symbol <- ifelse(is.na(gene_sym) | !nzchar(gene_sym), paste0("gene_", seq_along(genes_gr)), gene_sym)

# Define TSS and Promoters
tss_gr <- GenomicRanges::resize(genes_gr, width = 1L, fix = "start")
prom_gr <- GenomicRanges::promoters(genes_gr, upstream = as.integer(opts$promoter_upstream), downstream = as.integer(opts$promoter_downstream))

nearest_hits <- GenomicRanges::distanceToNearest(q_gr, tss_gr, ignore.strand = TRUE)
nearest_gene <- rep(NA_character_, length(q_gr))
signed_dist <- rep(NA_integer_, length(q_gr))
if (length(nearest_hits) > 0L) {
  qh <- S4Vectors::queryHits(nearest_hits)
  sh <- S4Vectors::subjectHits(nearest_hits)
  nearest_gene[qh] <- genes_gr$symbol[sh]
  q_mid <- as.integer((GenomicRanges::start(q_gr)[qh] + GenomicRanges::end(q_gr)[qh]) / 2)
  t_pos <- GenomicRanges::start(tss_gr)[sh]
  st_sgn <- ifelse(as.character(GenomicRanges::strand(genes_gr)[sh]) == "-", -1L, 1L)
  signed_dist[qh] <- (q_mid - t_pos) * st_sgn
}

in_prom <- GenomicRanges::countOverlaps(q_gr, prom_gr, ignore.strand = TRUE) > 0L
in_body <- GenomicRanges::countOverlaps(q_gr, genes_gr, ignore.strand = TRUE) > 0L
genomic_context <- ifelse(in_prom, "Promoter",
                   ifelse(in_body, "GeneBody",
                   ifelse(!is.na(signed_dist) & signed_dist > 0 & signed_dist <= 2000L, "Downstream", "Distal_Intergenic")))

inp_df$nearest_gene <- nearest_gene
inp_df$distance_to_tss <- signed_dist
inp_df$genomic_context <- genomic_context

# Optional CpG Island / Shore (+-2kb) / Shelf (2-4kb) / OpenSea
if (!is.null(opts$cpg_islands) && nzchar(opts$cpg_islands) && file.exists(opts$cpg_islands)) {
  cgi <- data.table::fread(opts$cpg_islands, header = FALSE, data.table = FALSE)
  cgi_gr <- GenomicRanges::GRanges(seqnames = as.character(cgi[[1L]]), ranges = IRanges::IRanges(start = as.integer(cgi[[2L]]), end = as.integer(cgi[[3L]])))
  d_cgi <- GenomicRanges::distanceToNearest(q_gr, cgi_gr, ignore.strand = TRUE)
  cpg_rel <- rep("OpenSea", length(q_gr))
  if (length(d_cgi) > 0L) {
    dist_v <- S4Vectors::mcols(d_cgi)$distance
    qh <- S4Vectors::queryHits(d_cgi)
    cpg_rel[qh] <- ifelse(dist_v == 0L, "Island", ifelse(dist_v <= 2000L, "Shore", ifelse(dist_v <= 4000L, "Shelf", "OpenSea")))
  }
  inp_df$cpg_context <- cpg_rel
}

ann_tsv <- file.path(opts$output_dir, "annotated_methylation.tsv")
write_tsv(inp_df, ann_tsv)

# Optional GMT ORA via clusterProfiler::enricher
ora_tsv <- NULL
ora_universe_source <- NULL
n_ora_universe <- NULL
if (!is.null(opts$gmt) && nzchar(opts$gmt) && file.exists(opts$gmt) && requireNamespace("clusterProfiler", quietly = TRUE)) {
  t2g <- clusterProfiler::read.gmt(opts$gmt)
  target_genes <- unique(inp_df$nearest_gene[!is.na(inp_df$nearest_gene) & inp_df$genomic_context %in% c("Promoter", "GeneBody")])
  univ <- unique(genes_gr$symbol)
  ora_universe_source <- "gtf_all_genes"
  if (!is.null(opts$all_tested_table) && nzchar(opts$all_tested_table) && file.exists(opts$all_tested_table)) {
    bg_df <- read_table(opts$all_tested_table)
    if (nrow(bg_df) > 0L) {
      bg_lc <- tolower(colnames(bg_df))
      bg_ch <- colnames(bg_df)[which(bg_lc %in% c("chrom", "chr", "chromosome"))[1L]]
      bg_st <- colnames(bg_df)[which(bg_lc %in% c("start", "pos"))[1L]]
      bg_en <- colnames(bg_df)[which(bg_lc %in% c("end", "stop"))[1L]]
      if (!is.na(bg_ch) && !is.na(bg_st)) {
        if (is.na(bg_en)) bg_en <- bg_st
        bg_gr <- GenomicRanges::GRanges(
          seqnames = as.character(bg_df[[bg_ch]]),
          ranges = IRanges::IRanges(start = as.integer(bg_df[[bg_st]]), end = as.integer(bg_df[[bg_en]]))
        )
        bg_in_gene <- (GenomicRanges::countOverlaps(bg_gr, prom_gr, ignore.strand = TRUE) > 0L) |
          (GenomicRanges::countOverlaps(bg_gr, genes_gr, ignore.strand = TRUE) > 0L)
        bg_hits <- GenomicRanges::distanceToNearest(bg_gr[bg_in_gene], tss_gr, ignore.strand = TRUE)
        bg_genes <- unique(genes_gr$symbol[S4Vectors::subjectHits(bg_hits)])
        bg_genes <- bg_genes[!is.na(bg_genes) & nzchar(bg_genes)]
        if (length(bg_genes) >= length(target_genes)) {
          univ <- unique(c(bg_genes, target_genes))
          ora_universe_source <- "all_tested_table"
        }
      }
    }
  }
  n_ora_universe <- length(univ)
  if (length(target_genes) >= 5L) {
    enr <- tryCatch(clusterProfiler::enricher(gene = target_genes, universe = univ, TERM2GENE = t2g, pvalueCutoff = 0.2, qvalueCutoff = 0.2), error = function(e) NULL)
    if (!is.null(enr) && nrow(as.data.frame(enr)) > 0L) {
      ora_tsv <- file.path(opts$output_dir, "methylation_ora.tsv")
      write_tsv(as.data.frame(enr), ora_tsv)
    }
  }
}

# Genomic context barplot
ctx_tab <- as.data.frame(table(Context = inp_df$genomic_context), stringsAsFactors = FALSE)
colnames(ctx_tab) <- c("Context", "Count")
ctx_tab$Pct <- round(100 * ctx_tab$Count / sum(ctx_tab$Count), 1)
p <- ggplot2::ggplot(ctx_tab, ggplot2::aes(x = stats::reorder(Context, -Count), y = Count, fill = Context)) +
  ggplot2::geom_col(width = 0.62, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(label = paste0(Count, " (", Pct, "%)")), vjust = -0.35, size = 3.5) +
  ggplot2::scale_fill_manual(values = phi_palette(nrow(ctx_tab))) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
  ggplot2::labs(title = "Genomic Context Distribution of Differentially Methylated Loci", x = NULL, y = "Number of Loci / Regions") +
  theme_phi(base_size = 11)

fig_path <- file.path(opts$output_dir, "meth_annotation_context.png")
save_ggplot(p, fig_path, width = 7.6, height = 5.2)

art <- write_artifact(ann_tsv, "meth_annotate", "Annotated Methylation Regions/Loci", inputs = c(opts$input, opts$gtf))

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  n_annotated = nrow(inp_df),
  context_counts = as.list(setNames(ctx_tab$Count, ctx_tab$Context)),
  annotated_tsv = normalizePath(ann_tsv, mustWork = FALSE),
  ora_tsv = if (!is.null(ora_tsv)) normalizePath(ora_tsv, mustWork = FALSE) else NULL,
  ora_universe_source = ora_universe_source,
  n_ora_universe = n_ora_universe,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
