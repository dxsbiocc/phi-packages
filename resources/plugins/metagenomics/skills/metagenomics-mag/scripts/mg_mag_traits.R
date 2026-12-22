#!/usr/bin/env Rscript
# mg_mag_traits.R — Aggregate MAG AMR/virulence tables (AMRFinderPlus / ABRicate / RGI)
# and evaluate core KEGG metabolic module completeness from a MAG KO matrix + heatmap.

suppressPackageStartupMessages({
  library(pheatmap)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--ko_matrix", dest = "ko_matrix", type = "character", default = NULL,
       help = "MAG KO x bin matrix TSV (from mg_mag_function.R)"),
  list(flag = "--amr_table", dest = "amr_table", type = "character", default = NULL,
       help = "Optional combined AMRFinderPlus / ABRicate TSV with bin_id and gene/class columns"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mag_traits",
       help = "Output directory")
), description = "MAG AMR/virulence trait aggregation and core KEGG metabolic module completeness.")

if (is.null(opts$ko_matrix) && is.null(opts$amr_table)) fail("Provide at least --ko_matrix or --amr_table.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
artifacts <- list()

# Core microbial KEGG modules (simplified curated KO sets)
CORE_MODULES <- list(
  Glycolysis_M00001 = c("K00844", "K01810", "K00850", "K01623", "K01803", "K00134", "K00927", "K01834", "K01689", "K00873"),
  TCA_Cycle_M00009 = c("K01647", "K01681", "K00031", "K00164", "K01902", "K00239", "K01679", "K00024"),
  Butyrate_buk_M00579 = c("K00626", "K00074", "K01715", "K00248", "K00634", "K00929"),
  Propionate_succinate = c("K01847", "K05606", "K01848", "K01849"),
  Sulfate_Reduction_M00596 = c("K00958", "K00394", "K00395", "K11180", "K11181"),
  Denitrification_M00529 = c("K00370", "K00371", "K00368", "K04561", "K00376"),
  Nitrogen_Fixation_M00175 = c("K02588", "K02586", "K02591"),
  B12_Cobalamin_M00122 = c("K02224", "K02225", "K02227", "K02228", "K02231", "K02232")
)

metab_summary <- NULL
if (!is.null(opts$ko_matrix) && file.exists(opts$ko_matrix)) {
  ko_mat <- read_abundance_matrix(opts$ko_matrix)
  present <- ko_mat > 0
  comp_mat <- matrix(0, nrow = length(CORE_MODULES), ncol = ncol(present),
                     dimnames = list(names(CORE_MODULES), colnames(present)))
  for (mn in names(CORE_MODULES)) {
    req <- CORE_MODULES[[mn]]
    hits <- intersect(req, rownames(present))
    if (length(hits) > 0L) {
      comp_mat[mn, ] <- round(colSums(present[hits, , drop = FALSE]) / length(req), 4)
    }
  }
  comp_tsv <- file.path(opts$output_dir, "mag_kegg_module_completeness.tsv")
  data.table::fwrite(cbind(data.frame(module = rownames(comp_mat), stringsAsFactors = FALSE), as.data.frame(comp_mat, check.names = FALSE)),
                     comp_tsv, sep = "\t")
  artifacts$metabolism_tsv <- write_artifact(comp_tsv, tool = "mg_mag_traits.R", title = "MAG Core KEGG Module Completeness", inputs = opts$ko_matrix)

  hm_png <- file.path(opts$output_dir, "mag_metabolism_heatmap.png")
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(hm_png, width = 9, height = 5.5, units = "in", res = 300)
  else png(hm_png, width = 9, height = 5.5, units = "in", res = 300)
  pheatmap::pheatmap(comp_mat, cluster_rows = FALSE, show_colnames = ncol(comp_mat) <= 40L,
                     main = "MAG Core Metabolic Module Completeness (0 - 1)")
  invisible(dev.off())
  artifacts$metabolism_png <- write_artifact(hm_png, tool = "mg_mag_traits.R", title = "MAG Metabolic Completeness Heatmap", inputs = opts$ko_matrix)
  metab_summary <- list(n_mags = ncol(comp_mat), n_modules = nrow(comp_mat))
}

amr_summary <- NULL
if (!is.null(opts$amr_table) && file.exists(opts$amr_table)) {
  adf <- read_table_auto(opts$amr_table)
  lc <- tolower(colnames(adf))
  b_hits <- which(lc %in% c("bin_id", "mag_id", "genome", "mag", "#file", "file", "name", "input_file_name", "sample"))
  g_hits <- which(lc %in% c("gene symbol", "gene_symbol", "gene_name", "gene", "element symbol", "aro", "product"))
  if (length(b_hits) == 0L || length(g_hits) == 0L) {
    fail(paste0("AMR table must contain bin/sample column (e.g. bin_id, input_file_name, #FILE) and gene column (e.g. gene_symbol, gene_name, GENE); got: ", paste(colnames(adf), collapse = ", ")))
  }
  b_col <- colnames(adf)[[b_hits[[1L]]]]
  g_col <- colnames(adf)[[g_hits[[1L]]]]
  tab <- as.data.frame.matrix(table(adf[[b_col]], adf[[g_col]]))
  amr_tsv <- file.path(opts$output_dir, "mag_amr_gene_matrix.tsv")
  data.table::fwrite(cbind(data.frame(bin_id = rownames(tab), stringsAsFactors = FALSE), tab), amr_tsv, sep = "\t")
  artifacts$amr_matrix_tsv <- write_artifact(amr_tsv, tool = "mg_mag_traits.R", title = "MAG AMR/Virulence Gene Matrix", inputs = opts$amr_table)
  amr_summary <- list(
    n_mags_with_hits = nrow(tab),
    n_unique_genes = ncol(tab),
    caveat = "Sequence homology predictions only; does not establish phenotypic antimicrobial resistance."
  )
}

emit(list(
  tool = "mg_mag_traits.R",
  metabolism = metab_summary,
  amr_traits = amr_summary,
  artifacts = artifacts
))
