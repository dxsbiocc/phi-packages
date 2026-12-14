#!/usr/bin/env Rscript
# meth_inspect.R — Inspect Illumina IDAT directories, Bismark .cov(.gz) / MethylDackel
# .bedGraph(.gz) files, or CpG/probe x sample beta/M-value matrices + metadata alignment.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL)
), description = "Inspect DNA methylation inputs (IDAT, Bismark/bedGraph, or beta/M-value matrix)")

inp <- opts$input
if (!file.exists(inp) && !dir.exists(inp)) fail(paste0("Input path not found: ", inp))

res <- list(input = normalizePath(inp, mustWork = FALSE))

if (dir.exists(inp)) {
  idats <- list.files(inp, pattern = "_(Red|Grn)\\.idat(\\.gz)?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  covs <- list.files(inp, pattern = "\\.(cov|bedGraph|bedgraph)(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  if (length(idats) > 0L) {
    basenames <- unique(sub("_(Red|Grn)\\.idat(\\.gz)?$", "", basename(idats), ignore.case = TRUE))
    res$input_format <- "illumina_idat_dir"
    res$n_idat_files <- length(idats)
    res$n_samples_detected <- length(basenames)
    res$sample_basenames <- as.list(head(basenames, 20L))
    res$recommended_next_tool <- "meth_merge --idat_dir <dir> --norm noob"
  } else if (length(covs) > 0L) {
    res$input_format <- "bisulfite_coverage_dir"
    res$n_files <- length(covs)
    res$sample_files <- as.list(head(basename(covs), 20L))
    res$recommended_next_tool <- "meth_merge --inputs <dir>"
  } else {
    fail(paste0("Directory contains neither .idat nor .cov/.bedGraph files: ", inp))
  }
} else if (grepl("\\.(cov|bedGraph|bedgraph)(\\.gz)?$", inp, ignore.case = TRUE)) {
  dt <- data.table::fread(inp, nrows = 10000L, header = FALSE, data.table = FALSE)
  res$input_format <- if (ncol(dt) >= 6L) "bismark_cov" else "methyl_bedgraph"
  res$n_columns <- ncol(dt)
  res$preview_rows <- nrow(dt)
  if (ncol(dt) >= 6L) {
    cov <- suppressWarnings(as.numeric(dt[[5L]]) + as.numeric(dt[[6L]]))
    res$median_coverage_preview <- stats::median(cov, na.rm = TRUE)
  }
} else {
  mm <- read_meth_matrix(inp)
  mat <- mm$mat
  ids <- rownames(mat)
  is_cg <- mean(grepl("^cg[0-9]+", ids)) > 0.3
  coords <- parse_cpg_coords(ids)
  has_coords <- mean(!is.na(coords$pos)) > 0.3
  res$input_format <- "methylation_matrix"
  res$scale <- mm$scale
  res$id_type <- if (is_cg) "illumina_cpg_probe" else if (has_coords) "chr_pos_coordinate" else "generic_feature"
  res$n_features <- nrow(mat)
  res$n_samples <- ncol(mat)
  res$value_range <- round(range(mat[is.finite(mat)]), 4)
  res$missing_pct <- round(100 * mean(!is.finite(mat)), 3)
  res$samples <- as.list(head(colnames(mat), 25L))

  if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
    meta <- read_table(opts$metadata)
    scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
    if (!(scol %in% colnames(meta))) fail(paste0("sample_col '", scol, "' not found in metadata."))
    ov <- intersect(colnames(mat), as.character(meta[[scol]]))
    res$metadata_overlap <- list(
      sample_col = scol,
      n_metadata_rows = nrow(meta),
      n_matched_samples = length(ov),
      group_counts = if (!is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
        as.list(table(meta[[opts$group_col]][as.character(meta[[scol]]) %in% ov]))
      } else NULL
    )
  }
}

emit(res)
