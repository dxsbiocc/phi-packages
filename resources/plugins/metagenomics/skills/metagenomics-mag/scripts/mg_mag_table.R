#!/usr/bin/env Rscript
# mg_mag_table.R — Left-join CheckM2 quality + GTDB-Tk taxonomy + CoverM abundance + dRep clusters
# into a unified MAG master table and phylum composition barplot.

suppressPackageStartupMessages({
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--qc_table", dest = "qc_table", type = "character", default = NULL,
       help = "MAG QC table (from mg_mag_qc.R or CheckM2 quality_report.tsv)"),
  list(flag = "--gtdb", dest = "gtdb", type = "character", default = NULL,
       help = "Optional GTDB-Tk summary TSV (gtdbtk.bac120.summary.tsv)"),
  list(flag = "--coverm", dest = "coverm", type = "character", default = NULL,
       help = "Optional CoverM genome abundance TSV"),
  list(flag = "--drep", dest = "drep", type = "character", default = NULL,
       help = "Optional dRep Cdb.csv cluster table"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mag_table",
       help = "Output directory")
), description = "Join CheckM2, GTDB-Tk, CoverM, and dRep into a unified MAG master table.")

if (is.null(opts$qc_table)) fail("--qc_table is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) sub("\\.(fa|fna|fasta)(\\.gz)?$", "", trimws(as.character(x)), ignore.case = TRUE)

tbl <- read_table_auto(opts$qc_table)
colnames(tbl)[[1L]] <- "bin_id"
tbl$bin_id <- clean_id(tbl$bin_id)

if (!is.null(opts$gtdb) && file.exists(opts$gtdb)) {
  g <- read_table_auto(opts$gtdb)
  colnames(g)[[1L]] <- "bin_id"
  g$bin_id <- clean_id(g$bin_id)
  if ("classification" %in% colnames(g)) {
    g$phylum <- sub(".*p__([^;]+).*", "\\1", g$classification)
    g$phylum[!grepl("p__", g$classification)] <- "Unclassified"
    g$genus <- sub(".*g__([^;]+).*", "\\1", g$classification)
    g$genus[!grepl("g__", g$classification)] <- "Unclassified"
  }
  keep_g <- intersect(c("bin_id", "classification", "phylum", "genus", "fastani_reference", "fastani_ani"), colnames(g))
  tbl <- merge(tbl, g[, keep_g, drop = FALSE], by = "bin_id", all.x = TRUE, sort = FALSE)
}

if (!is.null(opts$drep) && file.exists(opts$drep)) {
  d <- read_table_auto(opts$drep)
  if ("genome" %in% colnames(d) && "secondary_cluster" %in% colnames(d)) {
    d$bin_id <- clean_id(d$genome)
    tbl <- merge(tbl, d[, c("bin_id", "secondary_cluster"), drop = FALSE], by = "bin_id", all.x = TRUE, sort = FALSE)
  }
}

if (!is.null(opts$coverm) && file.exists(opts$coverm)) {
  cv <- read_table_auto(opts$coverm)
  colnames(cv)[[1L]] <- "bin_id"
  cv$bin_id <- clean_id(cv$bin_id)
  num_cols <- setdiff(colnames(cv), "bin_id")
  cv_mat <- apply(cv[, num_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x)))
  cv_sum <- data.frame(
    bin_id = cv$bin_id,
    mean_abundance = round(rowMeans(cv_mat, na.rm = TRUE), 4),
    prevalence_samples = rowSums(cv_mat > 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  tbl <- merge(tbl, cv_sum, by = "bin_id", all.x = TRUE, sort = FALSE)
}

out_tsv <- file.path(opts$output_dir, "mag_master_table.tsv")
data.table::fwrite(tbl, out_tsv, sep = "\t")
artifacts <- list(
  mag_table_tsv = write_artifact(out_tsv, tool = "mg_mag_table.R", title = "Unified MAG Master Table", inputs = opts$qc_table)
)

if ("phylum" %in% colnames(tbl)) {
  ph_df <- as.data.frame(table(phylum = ifelse(is.na(tbl$phylum) | !nzchar(tbl$phylum), "Unclassified", tbl$phylum)),
                         stringsAsFactors = FALSE)
  colnames(ph_df) <- c("phylum", "count")
  ph_df <- ph_df[order(-ph_df$count), , drop = FALSE]
  p <- ggplot(head(ph_df, 15L), aes(x = reorder(phylum, count), y = count)) +
    geom_col(fill = "#1B4F72", width = 0.7, color = "black", linewidth = 0.25) +
    coord_flip() +
    labs(title = "MAG Taxonomic Breakdown (GTDB Phylum)", x = NULL, y = "Number of MAGs") +
    theme_phi()
  png_path <- file.path(opts$output_dir, "mag_phylum_counts.png")
  save_png(p, png_path, width = 8, height = 5.2)
  artifacts$phylum_png <- write_artifact(png_path, tool = "mg_mag_table.R", title = "MAG Phylum Breakdown Plot", inputs = c(opts$qc_table, opts$gtdb))
}

emit(list(
  tool = "mg_mag_table.R",
  n_mags = nrow(tbl),
  n_columns = ncol(tbl),
  n_unique_clusters = if ("secondary_cluster" %in% colnames(tbl)) length(unique(na.omit(tbl$secondary_cluster))) else NULL,
  artifacts = artifacts
))
