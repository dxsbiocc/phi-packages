#!/usr/bin/env Rscript
# rna_geo_import: Import NCBI GEO Series Matrix (.txt/.txt.gz) via GEOquery::getGEO() OR
# raw Affymetrix .CEL microarray files via affy::rma() / oligo::rma(), with GEO2R auto-log2,
# limma quantile normalization, and strict probe-to-gene rules:
#   - One-to-many probes (1 probe -> multiple genes): DROPPED by default
#   - Many-to-one probes (multiple probes -> 1 gene): AVERAGED via limma::avereps() by default

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(GEOquery)
  library(Biobase)
  library(limma)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--series_matrix", dest = "series_matrix", type = "character", default = NULL, help = "Local GEO Series Matrix file (.txt or .txt.gz)."),
    list(flag = "--cel_dir", dest = "cel_dir", type = "character", default = NULL, help = "Directory of raw Affymetrix .CEL/.CEL.gz files for RMA normalization."),
    list(flag = "--cel_method", dest = "cel_method", type = "character", default = "rma", help = "Raw Affy CEL normalization: rma | mas5 (default rma)."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--platform_table", dest = "platform_table", type = "character", default = NULL, help = "Optional GPL platform annotation TSV/CSV."),
    list(flag = "--annotation_pkg", dest = "annotation_pkg", type = "character", default = NULL, help = "Optional Bioconductor chip DB package (e.g. hgu133plus2.db)."),
    list(flag = "--probe_col", dest = "probe_col", type = "character", default = NULL, help = "Probe ID column in platform table."),
    list(flag = "--gene_col", dest = "gene_col", type = "character", default = NULL, help = "Gene symbol column in platform table."),
    list(flag = "--multi_gene_probes", dest = "multi_gene_probes", type = "character", default = "drop", help = "One-to-many probe handling: drop (default) | first."),
    list(flag = "--probe_collapse", dest = "probe_collapse", type = "character", default = "mean", help = "Many-to-one probe collapse: mean (default, limma::avereps) | median | max_mean."),
    list(flag = "--auto_log2", dest = "auto_log2", type = "logical", default = TRUE, help = "Auto-apply log2(x+1) if linear microarray intensities are detected (GEO2R rule)."),
    list(flag = "--quantile_norm", dest = "quantile_norm", type = "logical", default = FALSE, help = "Apply limma::normalizeBetweenArrays(method='quantile') on series matrix.")
  ),
  description = "Import GEO Series Matrix or raw Affymetrix .CEL files with RMA/quantile normalization and probe-to-gene collapse."
)

if ((is.null(opts$series_matrix) || !nzchar(opts$series_matrix)) && (is.null(opts$cel_dir) || !nzchar(opts$cel_dir))) {
  fail("Provide either --series_matrix or --cel_dir.")
}

warnings_list <- character(0)
series_acc <- NA_character_
series_title <- NA_character_
platform_id <- NA_character_
norm_method_used <- "none"
log2_applied <- FALSE

if (!is.null(opts$cel_dir) && nzchar(opts$cel_dir)) {
  # --- Raw Affymetrix .CEL pipeline (affy::rma / oligo::rma) ---
  if (!dir.exists(opts$cel_dir)) fail(paste("cel_dir not found:", opts$cel_dir))
  cel_files <- list.files(opts$cel_dir, pattern = "\\.cel(\\.gz)?$", ignore.case = TRUE, full.names = TRUE)
  if (length(cel_files) == 0L) fail(paste("No .CEL files found in:", opts$cel_dir))

  eset <- NULL
  if (identical(tolower(opts$cel_method), "mas5") && requireNamespace("affy", quietly = TRUE)) {
    raw_affy <- suppressMessages(suppressWarnings(affy::ReadAffy(filenames = cel_files)))
    eset <- suppressMessages(suppressWarnings(affy::mas5(raw_affy)))
    expr_mat <- log2(pmax(Biobase::exprs(eset), 1))
    norm_method_used <- "affy::mas5_log2"
    log2_applied <- TRUE
    platform_id <- Biobase::annotation(eset)
  } else {
    # Try affy::rma first (3' IVT arrays), fall back to oligo::rma (Gene/Exon ST arrays)
    eset <- tryCatch({
      if (!requireNamespace("affy", quietly = TRUE)) stop("affy unavailable")
      raw_affy <- suppressMessages(suppressWarnings(affy::ReadAffy(filenames = cel_files)))
      norm_method_used <<- "affy::rma"
      suppressMessages(suppressWarnings(affy::rma(raw_affy)))
    }, error = function(e_affy) {
      if (!requireNamespace("oligo", quietly = TRUE)) {
        fail(paste("affy::rma failed and oligo is unavailable:", conditionMessage(e_affy)))
      }
      raw_oligo <- suppressMessages(suppressWarnings(oligo::read.celfiles(cel_files)))
      norm_method_used <<- "oligo::rma"
      suppressMessages(suppressWarnings(oligo::rma(raw_oligo)))
    })
    expr_mat <- Biobase::exprs(eset)
    log2_applied <- TRUE
    platform_id <- tryCatch(as.character(Biobase::annotation(eset)[[1L]]), error = function(e) NA_character_)
  }
  colnames(expr_mat) <- sub("\\.cel(\\.gz)?$", "", basename(colnames(expr_mat)), ignore.case = TRUE)
  meta_df <- data.frame(
    sample = colnames(expr_mat),
    cel_file = basename(cel_files),
    stringsAsFactors = FALSE
  )
} else {
  # --- GEO Series Matrix pipeline (GEOquery::getGEO) ---
  if (!file.exists(opts$series_matrix)) fail(paste("Series matrix not found:", opts$series_matrix))
  gse <- tryCatch(
    suppressMessages(suppressWarnings(GEOquery::getGEO(filename = opts$series_matrix, getGPL = FALSE))),
    error = function(e) fail(paste("GEOquery::getGEO failed:", conditionMessage(e)))
  )
  if (is.list(gse)) gse <- gse[[1L]]

  expr_mat <- Biobase::exprs(gse)
  pdata <- Biobase::pData(gse)
  exp_data <- Biobase::experimentData(gse)

  if (is.null(expr_mat) || nrow(expr_mat) == 0L || ncol(expr_mat) == 0L) {
    fail("GEO Series Matrix contains an empty expression table.")
  }

  series_acc <- tryCatch(as.character(exp_data@other$geo_accession[[1L]]), error = function(e) NA_character_)
  series_title <- tryCatch(as.character(exp_data@title[[1L]]), error = function(e) NA_character_)
  platform_id <- tryCatch(as.character(Biobase::annotation(gse)[[1L]]), error = function(e) NA_character_)

  meta_df <- data.frame(
    sample = colnames(expr_mat),
    title = if ("title" %in% colnames(pdata)) as.character(pdata$title) else colnames(expr_mat),
    source_name = if ("source_name_ch1" %in% colnames(pdata)) as.character(pdata$source_name_ch1) else NA_character_,
    stringsAsFactors = FALSE
  )
  char_cols <- grep("^characteristics_ch1", colnames(pdata), value = TRUE)
  for (cc in char_cols) {
    vals <- as.character(pdata[[cc]])
    has_colon <- grepl(":", vals, fixed = TRUE)
    if (any(has_colon, na.rm = TRUE)) {
      keys <- trimws(sub(":.*$", "", vals[has_colon]))
      key_name <- make.names(tolower(names(sort(table(keys), decreasing = TRUE))[[1L]]))
      cleaned <- ifelse(has_colon, trimws(sub("^[^:]+:", "", vals)), vals)
      if (!(key_name %in% colnames(meta_df))) {
        meta_df[[key_name]] <- cleaned
      } else {
        meta_df[[paste0(key_name, "_", cc)]] <- cleaned
      }
    }
  }

  # GEO2R auto-log2 check on raw linear intensities
  if (isTRUE(opts$auto_log2)) {
    qx <- as.numeric(stats::quantile(expr_mat, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
    if ((qx[5] > 100) || ((qx[6] - qx[1] > 50) && (qx[2] > 0))) {
      expr_mat <- log2(pmax(expr_mat, 0) + 1)
      log2_applied <- TRUE
      norm_method_used <- "log2_plus_1"
    }
  }
  if (isTRUE(opts$quantile_norm)) {
    expr_mat <- limma::normalizeBetweenArrays(expr_mat, method = "quantile")
    norm_method_used <- if (log2_applied) "log2_plus_1+limma_quantile" else "limma_quantile"
  }
}

n_raw <- nrow(expr_mat)
inferred_scale <- infer_value_kind(expr_mat)
n_multi_gene_dropped <- 0L
n_many_to_one_merged <- 0L

# --- Probe-to-Gene mapping (1-to-many DROPPED; many-to-1 AVERAGED via limma::avereps) ---
collapse_probes <- function(mat_in, mapped_genes) {
  # Detect one-to-many separators: ///, //, ;, , or |
  is_multi <- !is.na(mapped_genes) & grepl("///|//|;|,|\\|", mapped_genes)
  if (any(is_multi)) {
    if (identical(tolower(opts$multi_gene_probes), "first")) {
      mapped_genes[is_multi] <- trimws(sub("(///|//|;|,|\\|).*$", "", mapped_genes[is_multi]))
    } else {
      n_multi_gene_dropped <<- sum(is_multi)
      mapped_genes[is_multi] <- NA_character_
    }
  }
  keep <- !is.na(mapped_genes) & nzchar(mapped_genes) & !(mapped_genes %in% c("---", "NA", "NULL"))
  if (sum(keep) == 0L) fail("0 probes matched valid single gene symbols.")
  sub_mat <- mat_in[keep, , drop = FALSE]
  sub_genes <- mapped_genes[keep]

  n_before <- nrow(sub_mat)
  mode_c <- tolower(opts$probe_collapse)
  if (identical(mode_c, "max_mean")) {
    rm <- rowMeans(sub_mat, na.rm = TRUE)
    ord <- order(sub_genes, -rm)
    sub_mat <- sub_mat[ord, , drop = FALSE]
    sub_genes <- sub_genes[ord]
    u <- !duplicated(sub_genes)
    out <- sub_mat[u, , drop = FALSE]
    rownames(out) <- sub_genes[u]
  } else if (identical(mode_c, "median")) {
    dt <- data.table::as.data.table(sub_mat)
    dt[, .gene := sub_genes]
    agg <- dt[, lapply(.SD, function(x) stats::median(x, na.rm = TRUE)), by = .gene]
    out <- as.matrix(agg[, -1L, with = FALSE])
    rownames(out) <- agg$.gene
  } else {
    # Default: many-to-one AVERAGE via limma::avereps()
    out <- limma::avereps(sub_mat, ID = sub_genes)
  }
  n_many_to_one_merged <<- as.integer(n_before - nrow(out))
  out
}

if (!is.null(opts$platform_table) && nzchar(opts$platform_table)) {
  gpl <- read_table_auto(opts$platform_table)
  pcol <- opts$probe_col %||% colnames(gpl)[[1L]]
  if (!(pcol %in% colnames(gpl))) fail(sprintf("probe_col '%s' not found in platform_table.", pcol))
  gcol <- opts$gene_col
  if (is.null(gcol) || !nzchar(gcol)) {
    cand <- grep("gene_symbol|symbol|gene_assignment|gene", colnames(gpl), ignore.case = TRUE, value = TRUE)
    if (length(cand) == 0L) fail("Could not infer --gene_col from platform_table; specify --gene_col explicitly.")
    gcol <- cand[[1L]]
  }
  if (!(gcol %in% colnames(gpl))) fail(sprintf("gene_col '%s' not found in platform_table.", gcol))
  # If a probe appears multiple times in GPL with distinct symbols, mark as one-to-many
  gpl_clean <- data.frame(
    probe = trimws(as.character(gpl[[pcol]])),
    gene = trimws(as.character(gpl[[gcol]])),
    stringsAsFactors = FALSE
  )
  gpl_clean <- unique(gpl_clean[!is.na(gpl_clean$probe) & nzchar(gpl_clean$probe), , drop = FALSE])
  dup_probes <- unique(gpl_clean$probe[duplicated(gpl_clean$probe)])
  if (length(dup_probes) > 0L) {
    # Collapse duplicate probe rows with '///' so multi_gene_probes rule handles them consistently
    dt_g <- data.table::as.data.table(gpl_clean)
    gpl_clean <- as.data.frame(dt_g[, .(gene = paste(unique(gene[nzchar(gene)]), collapse = " /// ")), by = probe])
  }
  probe_map <- stats::setNames(gpl_clean$gene, gpl_clean$probe)
  mapped_genes <- unname(probe_map[rownames(expr_mat)])
  expr_mat <- collapse_probes(expr_mat, mapped_genes)
} else if (!is.null(opts$annotation_pkg) && nzchar(opts$annotation_pkg)) {
  pkg <- opts$annotation_pkg
  if (!requireNamespace(pkg, quietly = TRUE)) fail(sprintf("Annotation package '%s' is not installed.", pkg))
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) fail("AnnotationDbi is required for --annotation_pkg.")
  db_obj <- getExportedValue(pkg, pkg)
  sel <- suppressMessages(AnnotationDbi::select(db_obj, keys = rownames(expr_mat), columns = "SYMBOL", keytype = "PROBEID"))
  sel <- unique(sel[!is.na(sel$SYMBOL) & nzchar(sel$SYMBOL), , drop = FALSE])
  dt_s <- data.table::as.data.table(sel)
  agg_s <- as.data.frame(dt_s[, .(SYMBOL = paste(unique(SYMBOL), collapse = " /// ")), by = PROBEID])
  probe_map <- stats::setNames(agg_s$SYMBOL, agg_s$PROBEID)
  mapped_genes <- unname(probe_map[rownames(expr_mat)])
  expr_mat <- collapse_probes(expr_mat, mapped_genes)
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
expr_df <- cbind(data.frame(gene = rownames(expr_mat), stringsAsFactors = FALSE), as.data.frame(round(expr_mat, 5L), check.names = FALSE))
expr_tsv <- file.path(outdir, "expression_matrix.tsv")
meta_tsv <- file.path(outdir, "sample_metadata.tsv")
write_tsv_utf8(expr_df, expr_tsv)
write_tsv_utf8(meta_df, meta_tsv)

inputs_used <- c(opts$series_matrix %||% "", opts$cel_dir %||% "", opts$platform_table %||% "")
params_used <- list(
  norm_method = norm_method_used,
  log2_applied = log2_applied,
  multi_gene_probes = opts$multi_gene_probes,
  probe_collapse = opts$probe_collapse
)
artifacts <- list(
  write_artifact(expr_tsv, "rna_geo_import", "Normalized GEO/Microarray expression matrix", inputs = inputs_used, parameters = params_used, shape = dim(expr_df)),
  write_artifact(meta_tsv, "rna_geo_import", "GEO/Microarray sample metadata", inputs = inputs_used, parameters = params_used, shape = dim(meta_df))
)

emit(list(
  tool = "rna_geo_import",
  series_accession = if (is.na(series_acc)) NULL else series_acc,
  series_title = if (is.na(series_title)) NULL else series_title,
  platform_id = if (is.na(platform_id)) NULL else platform_id,
  normalization = norm_method_used,
  log2_applied = isTRUE(log2_applied),
  probe_collapse = opts$probe_collapse,
  multi_gene_probes = opts$multi_gene_probes,
  n_multi_gene_probes_dropped = as.integer(n_multi_gene_dropped),
  n_many_to_one_probes_merged = as.integer(n_many_to_one_merged),
  n_samples = as.integer(ncol(expr_mat)),
  metadata_columns = as.list(colnames(meta_df)),
  n_features_raw = as.integer(n_raw),
  n_features_output = as.integer(nrow(expr_mat)),
  inferred_scale = inferred_scale,
  outputs = list(
    expression_matrix = expr_tsv,
    metadata = meta_tsv
  ),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
