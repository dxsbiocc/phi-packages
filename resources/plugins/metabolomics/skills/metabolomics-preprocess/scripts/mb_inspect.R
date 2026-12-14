#!/usr/bin/env Rscript
# Inspect metabolomics feature tables, metadata, raw mzML dirs, MS2 libraries, and pathway maps.

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--feature_table", dest = "feature_table", type = "character", default = NULL,
       help = "Feature intensity table TSV/CSV (xcms, MZmine, MS-DIAL, MetaboAnalyst, or generic)"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Biological group column in metadata (default group)"),
  list(flag = "--qc_label", dest = "qc_label", type = "character", default = NULL,
       help = "Explicit group label for pooled QC samples"),
  list(flag = "--blank_label", dest = "blank_label", type = "character", default = NULL,
       help = "Explicit group label for blank samples"),
  list(flag = "--mzml_dir", dest = "mzml_dir", type = "character", default = NULL,
       help = "Optional directory of raw mzML/mzXML/CDF files"),
  list(flag = "--ms2_lib", dest = "ms2_lib", type = "character", default = NULL,
       help = "Optional MSP or MGF spectral library file"),
  list(flag = "--pathway_map", dest = "pathway_map", type = "character", default = NULL,
       help = "Optional metabolite-to-pathway mapping TSV/CSV"),
  list(flag = "--compound_db", dest = "compound_db", type = "character", default = NULL,
       help = "Optional compound mass database TSV/CSV")
), description = "Inspect metabolomics inputs, formats, QC/blank samples, missingness, and RT units")

if (all(vapply(c(opts$feature_table, opts$metadata, opts$mzml_dir, opts$ms2_lib, opts$pathway_map, opts$compound_db),
               function(x) is.null(x) || !nzchar(x), logical(1)))) {
  fail("Provide at least one input (--feature_table, --metadata, --mzml_dir, --ms2_lib, --pathway_map, or --compound_db).")
}

res <- list(tool = "mb_inspect")

meta_obj <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta_obj <- read_metadata_table(opts$metadata, opts$sample_col)
  mdf <- meta_obj$df
  grp_counts <- if (opts$group_col %in% colnames(mdf)) {
    as.list(table(as.character(mdf[[opts$group_col]]), useNA = "ifany"))
  } else {
    NULL
  }
  res$metadata <- list(
    path = opts$metadata,
    n_rows = nrow(mdf),
    columns = colnames(mdf),
    sample_col = meta_obj$sample_col,
    group_col_present = opts$group_col %in% colnames(mdf),
    group_counts = grp_counts
  )
}

if (!is.null(opts$feature_table) && nzchar(opts$feature_table)) {
  ft <- read_feature_table(opts$feature_table)
  mat <- ft$intensity_mat
  vals <- as.numeric(mat)
  n_total <- length(vals)
  n_na <- sum(is.na(vals))
  n_zero <- sum(!is.na(vals) & vals == 0)
  n_neg <- sum(!is.na(vals) & vals < 0)
  pos_vals <- vals[is.finite(vals) & vals > 0]
  fin_vals <- vals[is.finite(vals)]

  likely_logged <- (n_neg > 0L) || (length(fin_vals) > 0L && max(fin_vals) <= 35 && stats::median(fin_vals) < 25)
  qc_info <- detect_qc_blank(
    ft$sample_names,
    meta_df = if (!is.null(meta_obj)) meta_obj$df else NULL,
    sample_col = if (!is.null(meta_obj)) meta_obj$sample_col else NULL,
    group_col = opts$group_col,
    qc_label = opts$qc_label,
    blank_label = opts$blank_label
  )

  alignment <- NULL
  if (!is.null(meta_obj)) {
    m_ids <- meta_obj$df[[meta_obj$sample_col]]
    matched <- intersect(ft$sample_names, m_ids)
    alignment <- list(
      n_matched = length(matched),
      in_table_only = setdiff(ft$sample_names, m_ids),
      in_metadata_only = setdiff(m_ids, ft$sample_names)
    )
  }

  res$feature_table <- list(
    path = opts$feature_table,
    detected_format = ft$format,
    n_features = nrow(mat),
    n_samples = ncol(mat),
    has_mz = any(is.finite(ft$mz)),
    has_rt = any(is.finite(ft$rt)),
    rt_unit = ft$rt_unit,
    missing_rate_na = round(n_na / max(1L, n_total), 4),
    missing_rate_na_or_zero = round((n_na + n_zero) / max(1L, n_total), 4),
    n_negative = as.integer(n_neg),
    min_value = if (length(fin_vals) > 0L) min(fin_vals) else NULL,
    median_positive = if (length(pos_vals) > 0L) stats::median(pos_vals) else NULL,
    max_value = if (length(fin_vals) > 0L) max(fin_vals) else NULL,
    likely_logged = isTRUE(likely_logged),
    n_qc_samples = length(qc_info$qc),
    n_blank_samples = length(qc_info$blank),
    n_bio_samples = length(qc_info$bio),
    qc_samples = qc_info$qc,
    blank_samples = qc_info$blank,
    metadata_alignment = alignment
  )
}

if (!is.null(opts$mzml_dir) && nzchar(opts$mzml_dir)) {
  if (!dir.exists(opts$mzml_dir)) fail(sprintf("mzml_dir not found: %s", opts$mzml_dir))
  files <- sort(list.files(opts$mzml_dir, pattern = "\\.(mzML|mzXML|cdf|nc)$", ignore.case = TRUE, full.names = TRUE))
  sizes_mb <- if (length(files) > 0L) round(sum(file.info(files)$size, na.rm = TRUE) / (1024^2), 2) else 0
  res$mzml_dir <- list(
    path = opts$mzml_dir,
    n_files = length(files),
    total_size_mb = sizes_mb,
    files = basename(files)
  )
}

if (!is.null(opts$ms2_lib) && nzchar(opts$ms2_lib)) {
  if (!file.exists(opts$ms2_lib)) fail(sprintf("ms2_lib not found: %s", opts$ms2_lib))
  lines <- readLines(opts$ms2_lib, warn = FALSE, encoding = "UTF-8")
  ext <- tolower(tools::file_ext(opts$ms2_lib))
  n_spec <- if (ext == "mgf" || any(grepl("^BEGIN IONS", lines))) {
    sum(grepl("^BEGIN IONS", lines))
  } else {
    sum(grepl("^Name:", lines, ignore.case = TRUE))
  }
  res$ms2_lib <- list(
    path = opts$ms2_lib,
    format = if (ext == "mgf" || any(grepl("^BEGIN IONS", lines))) "mgf" else "msp",
    n_spectra = as.integer(n_spec)
  )
}

if (!is.null(opts$pathway_map) && nzchar(opts$pathway_map)) {
  pm <- read_table_auto(opts$pathway_map)
  res$pathway_map <- list(path = opts$pathway_map, n_rows = nrow(pm), columns = colnames(pm))
}

if (!is.null(opts$compound_db) && nzchar(opts$compound_db)) {
  cdb <- read_table_auto(opts$compound_db)
  res$compound_db <- list(path = opts$compound_db, n_rows = nrow(cdb), columns = colnames(cdb))
}

emit(res)
