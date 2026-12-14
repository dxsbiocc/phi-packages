#!/usr/bin/env Rscript
# gen_interactions.R — Somatic co-occurrence & mutual exclusivity (maftools::somaticInteractions),
# 10 canonical Sanchez-Vega oncogenic signaling pathways (maftools::pathways), and optional
# two-cohort or clinical-group differential mutation testing (maftools::mafCompare).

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
  list(flag = "--compare_maf", dest = "compare_maf", type = "character", default = NULL),
  list(flag = "--clinical", dest = "clinical", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--case", dest = "case", type = "character", default = NULL),
  list(flag = "--control", dest = "control", type = "character", default = NULL),
  list(flag = "--top_genes", dest = "top_genes", type = "integer", default = 20L),
  list(flag = "--min_mut", dest = "min_mut", type = "integer", default = 3L),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Somatic interactions, Sanchez-Vega oncogenic pathways, and cohort comparison via maftools")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$maf)
maf_obj <- maftools::read.maf(maf = df, verbose = FALSE)

figures <- character(0)

# 1. Pairwise co-occurrence / mutual exclusivity via maftools::somaticInteractions
fig_int <- file.path(opts$output_dir, "somatic_interactions.png")
open_png_device(fig_int, width = 8.2, height = 7.6, res = 300)
si_res <- maftools::somaticInteractions(maf = maf_obj, top = max(5L, min(30L, as.integer(opts$top_genes))), pvalue = c(0.05, 0.1))
grDevices::dev.off()
figures <- c(figures, fig_int)

si_df <- as.data.frame(si_res)
if ("pValue" %in% colnames(si_df)) si_df$fdr <- signif(stats::p.adjust(si_df$pValue, method = "BH"), 4)
int_tsv <- file.path(opts$output_dir, "somatic_interactions.tsv")
write_tsv(si_df, int_tsv)

# 2. 10 canonical Sanchez-Vega (Cell 2018) oncogenic signaling pathways via maftools::pathways
pw_df <- tryCatch(as.data.frame(maftools::pathways(maf = maf_obj, plotType = NULL)), error = function(e) data.frame())
pw_tsv <- file.path(opts$output_dir, "oncogenic_pathways.tsv")
write_tsv(pw_df, pw_tsv)

# 3. Optional differential mutation comparison via maftools::mafCompare
comp_tsv <- NULL
if (!is.null(opts$compare_maf) && file.exists(opts$compare_maf)) {
  maf2 <- maftools::read.maf(maf = read_table(opts$compare_maf), verbose = FALSE)
  mc <- maftools::mafCompare(m1 = maf_obj, m2 = maf2, m1Name = "Cohort1", m2Name = "Cohort2", minMut = as.integer(opts$min_mut))
  comp_tsv <- file.path(opts$output_dir, "cohort_mutation_comparison.tsv")
  write_tsv(as.data.frame(mc$results), comp_tsv)
} else if (!is.null(opts$clinical) && !is.null(opts$group_col) && !is.null(opts$case) && !is.null(opts$control) && file.exists(opts$clinical)) {
  cl <- read_table(opts$clinical)
  scol <- if (!is.null(opts$sample_col) && opts$sample_col %in% colnames(cl)) opts$sample_col else colnames(cl)[[1L]]
  s_case <- as.character(cl[[scol]][as.character(cl[[opts$group_col]]) == opts$case])
  s_ctrl <- as.character(cl[[scol]][as.character(cl[[opts$group_col]]) == opts$control])
  if (length(s_case) >= 2L && length(s_ctrl) >= 2L) {
    m1 <- maftools::subsetMaf(maf = maf_obj, tsb = s_case)
    m2 <- maftools::subsetMaf(maf = maf_obj, tsb = s_ctrl)
    mc <- maftools::mafCompare(m1 = m1, m2 = m2, m1Name = opts$case, m2Name = opts$control, minMut = as.integer(opts$min_mut))
    comp_tsv <- file.path(opts$output_dir, "cohort_mutation_comparison.tsv")
    write_tsv(as.data.frame(mc$results), comp_tsv)
  }
}

art1 <- write_artifact(int_tsv, "gen_interactions", "Somatic Co-Occurrence & Mutual Exclusivity (maftools)", inputs = opts$maf)
art2 <- write_artifact(pw_tsv, "gen_interactions", "Sanchez-Vega Oncogenic Pathways (maftools)", inputs = opts$maf)

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  n_interaction_pairs = nrow(si_df),
  n_pathways_altered = nrow(pw_df),
  interactions_tsv = normalizePath(int_tsv, mustWork = FALSE),
  pathways_tsv = normalizePath(pw_tsv, mustWork = FALSE),
  comparison_tsv = if (!is.null(comp_tsv)) normalizePath(comp_tsv, mustWork = FALSE) else NULL,
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
