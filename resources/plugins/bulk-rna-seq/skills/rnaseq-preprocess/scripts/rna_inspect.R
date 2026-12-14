#!/usr/bin/env Rscript
# rna_inspect: Inspect expression matrix, metadata design collinearity, DE table, and GMT files.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--matrix", dest = "matrix", type = "character", default = NULL, help = "Expression matrix TSV/CSV."),
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Sample metadata TSV/CSV."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column in metadata."),
    list(flag = "--group_col", dest = "group_col", type = "character", default = "condition", help = "Condition column in metadata."),
    list(flag = "--batch_col", dest = "batch_col", type = "character", default = NULL, help = "Optional batch column in metadata."),
    list(flag = "--de_table", dest = "de_table", type = "character", default = NULL, help = "Optional DE table."),
    list(flag = "--gmt", dest = "gmt", type = "character", default = NULL, help = "Optional GMT gene-set file.")
  ),
  description = "Inspect bulk RNA-seq inputs (matrix, metadata design rank, DE table, GMT)."
)

warnings_list <- character(0)
res <- list(tool = "rna_inspect")
mat_samples <- NULL

if (!is.null(opts$matrix) && nzchar(opts$matrix)) {
  mat <- read_expression_matrix(opts$matrix)
  mat_samples <- colnames(mat)
  vals <- as.numeric(mat)
  finite_vals <- vals[is.finite(vals)]
  n_na <- sum(!is.finite(vals))
  all_nonneg_int <- (length(finite_vals) > 0L) && min(finite_vals) >= 0 && all(abs(finite_vals - round(finite_vals)) < 1e-6)
  col_sums <- colSums(mat, na.rm = TRUE)
  pct_zero <- if (length(finite_vals) > 0L) mean(finite_vals == 0) else 0
  res$matrix <- list(
    path = normalizePath(opts$matrix, winslash = "/", mustWork = FALSE),
    n_genes = as.integer(nrow(mat)),
    n_samples = as.integer(ncol(mat)),
    samples = as.list(mat_samples),
    min_value = if (length(finite_vals) > 0L) min(finite_vals) else NA_real_,
    max_value = if (length(finite_vals) > 0L) max(finite_vals) else NA_real_,
    median_col_sum = as.numeric(stats::median(col_sums)),
    min_col_sum = as.numeric(min(col_sums)),
    max_col_sum = as.numeric(max(col_sums)),
    all_nonnegative_integers = isTRUE(all_nonneg_int),
    fraction_zero = round(pct_zero, 4L),
    n_missing_values = as.integer(n_na)
  )
}

if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  md_samples <- md[[scol]]
  dup_samples <- unique(md_samples[duplicated(md_samples)])

  meta_out <- list(
    path = normalizePath(opts$metadata, winslash = "/", mustWork = FALSE),
    sample_col = scol,
    n_rows = as.integer(nrow(md)),
    columns = as.list(colnames(md))
  )

  if (!is.null(mat_samples)) {
    shared <- intersect(mat_samples, md_samples)
    missing_in_meta <- setdiff(mat_samples, md_samples)
    extra_in_meta <- setdiff(md_samples, mat_samples)
    meta_out$n_shared_samples <- as.integer(length(shared))
    meta_out$missing_metadata_samples <- as.list(missing_in_meta)
    meta_out$extra_metadata_samples <- as.list(extra_in_meta)
    if (length(missing_in_meta) > 0L) {
      warnings_list <- c(warnings_list, sprintf("Missing metadata for %d matrix sample(s): %s", length(missing_in_meta), paste(utils::head(missing_in_meta, 5L), collapse = ", ")))
    }
  }

  gcol <- opts$group_col
  if (!is.null(gcol) && nzchar(gcol) && gcol %in% colnames(md)) {
    gvals <- trimws(as.character(md[[gcol]]))
    gvals <- gvals[!is.na(gvals) & nzchar(gvals)]
    tbl <- table(gvals)
    meta_out$group_col <- gcol
    meta_out$group_counts <- as.list(as.integer(tbl))
    names(meta_out$group_counts) <- names(tbl)
  }

  bcol <- opts$batch_col
  if (!is.null(bcol) && nzchar(bcol)) {
    if (!(bcol %in% colnames(md))) {
      warnings_list <- c(warnings_list, sprintf("Additive design unchecked: batch_col '%s' not found in metadata.", bcol))
    } else if (!(gcol %in% colnames(md))) {
      warnings_list <- c(warnings_list, sprintf("Additive design unchecked: group_col '%s' not found in metadata.", gcol))
    } else {
      # Align strictly to matrix samples when matrix is provided
      sub_md <- md
      invalid_reason <- NULL
      if (!is.null(mat_samples)) {
        if (length(dup_samples) > 0L && any(dup_samples %in% mat_samples)) {
          invalid_reason <- "duplicate sample IDs in metadata"
        } else if (!all(mat_samples %in% md_samples)) {
          invalid_reason <- "some matrix samples are missing from metadata"
        } else {
          sub_md <- md[match(mat_samples, md_samples), , drop = FALSE]
        }
      } else if (length(dup_samples) > 0L) {
        invalid_reason <- "duplicate sample IDs in metadata"
      }

      if (is.null(invalid_reason)) {
        g_vec <- trimws(as.character(sub_md[[gcol]]))
        b_vec <- trimws(as.character(sub_md[[bcol]]))
        if (any(is.na(g_vec) | !nzchar(g_vec)) || any(is.na(b_vec) | !nzchar(b_vec))) {
          invalid_reason <- "blank or missing group/batch labels"
        } else if (length(unique(g_vec)) < 2L) {
          invalid_reason <- "group_col has fewer than 2 distinct levels"
        } else if (length(unique(b_vec)) < 2L) {
          invalid_reason <- "batch_col has fewer than 2 distinct levels"
        }
      }

      if (!is.null(invalid_reason)) {
        warnings_list <- c(warnings_list, sprintf("Additive design unchecked (%s).", invalid_reason))
      } else {
        des_df <- data.frame(
          group = factor(trimws(as.character(sub_md[[gcol]]))),
          batch = factor(trimws(as.character(sub_md[[bcol]])))
        )
        mm <- stats::model.matrix(~ group + batch, data = des_df)
        rk <- qr(mm)$rank
        nc <- ncol(mm)
        confounded <- rk < nc
        meta_out$batch_collinearity <- list(
          group_col = gcol,
          batch_col = bcol,
          rank = as.integer(rk),
          n_columns = as.integer(nc),
          confounded = isTRUE(confounded)
        )
        if (confounded) {
          warnings_list <- c(warnings_list, sprintf("Batch '%s' and condition '%s' are collinear/confounded (rank %d < %d columns).", bcol, gcol, rk, nc))
        }
      }
    }
  }
  res$metadata <- meta_out
}

if (!is.null(opts$de_table) && nzchar(opts$de_table)) {
  de <- read_de_table(opts$de_table)
  n_sig <- sum(!is.na(de$padj) & de$padj <= 0.05 & abs(de$log2fc) >= 1.0)
  res$de_table <- list(
    path = normalizePath(opts$de_table, winslash = "/", mustWork = FALSE),
    n_genes = as.integer(nrow(de)),
    n_significant_default = as.integer(n_sig),
    has_stat = !all(is.na(de$stat)),
    has_padj = !all(is.na(de$padj))
  )
}

if (!is.null(opts$gmt) && nzchar(opts$gmt)) {
  gs <- read_gmt(opts$gmt)
  sizes <- vapply(gs, length, integer(1L))
  res$gmt <- list(
    path = normalizePath(opts$gmt, winslash = "/", mustWork = FALSE),
    n_sets = as.integer(length(gs)),
    min_set_size = as.integer(min(sizes)),
    median_set_size = as.numeric(stats::median(sizes)),
    max_set_size = as.integer(max(sizes))
  )
}

res$warnings <- as.list(warnings_list)
emit(res)
