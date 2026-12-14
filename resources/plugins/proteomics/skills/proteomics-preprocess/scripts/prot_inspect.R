#!/usr/bin/env Rscript
# prot_inspect.R — Inspect MaxQuant/DIA-NN/FragPipe/generic protein or PTM matrices:
# format detection, contaminant/decoy counts, raw vs log2 scale, missingness, metadata alignment,
# and batch-condition collinearity check.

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
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "condition"),
  list(flag = "--batch_col", dest = "batch_col", type = "character", default = NULL)
), description = "Inspect MS proteomics or PTM intensity matrix and sample metadata")

df <- read_table(opts$input)
det <- detect_prot_columns(df, opts$id_col)
mat <- as.matrix(apply(df[, det$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
colnames(mat) <- det$clean_names
mat[mat <= 0] <- NA_real_
scale_inf <- infer_prot_scale(mat)
contam <- is_contaminant_row(df, det$id_col)

sample_miss <- round(100 * colMeans(!is.finite(mat)), 2)
warnings_out <- character(0)
if (sum(contam) > 0L) warnings_out <- c(warnings_out, paste0(sum(contam), " contaminant/reverse/site-only rows detected; run prot_qc_impute to remove."))
if (scale_inf == "raw_intensity") warnings_out <- c(warnings_out, "Raw linear intensities detected; log2 transformation is required before normalization and limma/DEqMS.")

meta_info <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[[1L]]
  ov <- intersect(colnames(mat), as.character(meta[[scol]]))
  sub_m <- meta[as.character(meta[[scol]]) %in% ov, , drop = FALSE]
  grp_tab <- if (opts$group_col %in% colnames(sub_m)) as.list(table(sub_m[[opts$group_col]])) else NULL
  collinear <- FALSE
  if (!is.null(opts$batch_col) && opts$batch_col %in% colnames(sub_m) && opts$group_col %in% colnames(sub_m)) {
    ct <- table(sub_m[[opts$group_col]], sub_m[[opts$batch_col]])
    if (all(rowSums(ct > 0) == 1L) || all(colSums(ct > 0) == 1L)) {
      collinear <- TRUE
      warnings_out <- c(warnings_out, "Batch is completely confounded with condition; ComBat/batch adjustment cannot separate batch from biology!")
    }
  }
  meta_info <- list(
    sample_col = scol,
    n_matched_samples = length(ov),
    group_counts = grp_tab,
    batch_condition_confounded = collinear
  )
}

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  detected_format = det$format,
  id_col = det$id_col,
  n_rows = nrow(df),
  n_samples = ncol(mat),
  n_contaminants_decoys = sum(contam),
  inferred_scale = scale_inf,
  overall_missing_pct = round(100 * mean(!is.finite(mat)), 2),
  sample_missing_pct_range = c(min(sample_miss), max(sample_miss)),
  metadata_alignment = meta_info,
  warnings = as.list(warnings_out)
))
