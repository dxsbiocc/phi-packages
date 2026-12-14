#!/usr/bin/env Rscript
# gen_summary.R — Cohort somatic mutation summary, Ti/Tv substitution spectrum,
# MAF summary dashboard, and publication-grade waterfall oncoplot via maftools.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("maftools")

opts <- parse_cli(list(
  list(flag = "--maf", dest = "maf", type = "character", required = TRUE),
  list(flag = "--top_genes", dest = "top_genes", type = "integer", default = 20L),
  list(flag = "--include_silent", dest = "include_silent", type = "logical", default = TRUE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Cohort MAF summary, Ti/Tv spectrum, and waterfall oncoplot via maftools")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$maf)
maf_obj <- maftools::read.maf(maf = df, verbose = FALSE)

gene_sum <- as.data.frame(maftools::getGeneSummary(maf_obj))
samp_sum <- as.data.frame(maftools::getSampleSummary(maf_obj))
titv_res <- maftools::titv(maf = maf_obj, plot = FALSE, useSyn = opts$include_silent)
titv_df <- as.data.frame(titv_res$fraction.contribution)

gene_tsv <- file.path(opts$output_dir, "gene_summary.tsv")
samp_tsv <- file.path(opts$output_dir, "sample_summary.tsv")
titv_tsv <- file.path(opts$output_dir, "titv_summary.tsv")
write_tsv(gene_sum, gene_tsv)
write_tsv(samp_sum, samp_tsv)
write_tsv(titv_df, titv_tsv)

# 1. MAF summary dashboard (maftools::plotmafSummary)
fig_sum <- file.path(opts$output_dir, "maf_summary.png")
open_png_device(fig_sum, width = 10.5, height = 7.2, res = 300)
maftools::plotmafSummary(maf = maf_obj, rmOutlier = TRUE, addStat = "median", dashboard = TRUE, titvRaw = FALSE)
grDevices::dev.off()

# 2. Publication-grade waterfall oncoplot (maftools::oncoplot)
top_n <- max(5L, min(50L, as.integer(opts$top_genes)))
fig_onco <- file.path(opts$output_dir, "oncoplot.png")
open_png_device(fig_onco, width = 10.5, height = max(6.0, 0.28 * top_n + 2.5), res = 300)
maftools::oncoplot(maf = maf_obj, top = top_n, showTumorSampleBarcodes = nrow(samp_sum) <= 30L)
grDevices::dev.off()

art1 <- write_artifact(gene_tsv, "gen_summary", "Cohort Gene Mutation Summary (maftools)", inputs = opts$maf)
art2 <- write_artifact(fig_onco, "gen_summary", "Waterfall Oncoplot (maftools)", inputs = opts$maf)

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  n_samples = nrow(samp_sum),
  n_mutated_genes = nrow(gene_sum),
  top5_genes = as.list(head(as.character(gene_sum$Hugo_Symbol), 5L)),
  gene_summary_tsv = normalizePath(gene_tsv, mustWork = FALSE),
  sample_summary_tsv = normalizePath(samp_tsv, mustWork = FALSE),
  titv_tsv = normalizePath(titv_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_sum, mustWork = FALSE), normalizePath(fig_onco, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
