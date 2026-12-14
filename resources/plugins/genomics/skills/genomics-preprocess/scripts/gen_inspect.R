#!/usr/bin/env Rscript
# gen_inspect.R — Inspect a somatic MAF via maftools::read.maf, optional clinical metadata,
# and optional CBS/CNVkit .seg file: validates GDC fields, summarizes non-synonymous vs
# silent counts, VAF/depth availability, and sample overlap.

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
  list(flag = "--clinical", dest = "clinical", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--vaf_col", dest = "vaf_col", type = "character", default = NULL),
  list(flag = "--seg", dest = "seg", type = "character", default = NULL)
), description = "Inspect somatic MAF, clinical overlap, and optional CNV segments via maftools")

df <- read_table(opts$maf)
req_cols <- c("Hugo_Symbol", "Variant_Classification", "Variant_Type", "Tumor_Sample_Barcode")
miss <- setdiff(req_cols, colnames(df))
if (length(miss) > 0L) fail(paste0("MAF missing required GDC columns: ", paste(miss, collapse = ", ")))

maf_obj <- maftools::read.maf(maf = df, verbose = FALSE)
vaf <- detect_vaf_vector(df, opts$vaf_col)
has_vaf <- mean(is.finite(vaf)) > 0.1
has_ctx <- any(tolower(colnames(df)) %in% c("context", "triplet", "trinucleotide_context", "ref_context"))
maf_samples <- unique(as.character(df$Tumor_Sample_Barcode))

clin_ov <- NULL
if (!is.null(opts$clinical) && nzchar(opts$clinical) && file.exists(opts$clinical)) {
  cl <- read_table(opts$clinical)
  scol <- if (!is.null(opts$sample_col) && opts$sample_col %in% colnames(cl)) opts$sample_col else if ("Tumor_Sample_Barcode" %in% colnames(cl)) "Tumor_Sample_Barcode" else colnames(cl)[[1L]]
  ov <- intersect(maf_samples, as.character(cl[[scol]]))
  clin_ov <- list(sample_col = scol, n_clinical_rows = nrow(cl), n_overlapping_samples = length(ov))
}

seg_info <- NULL
if (!is.null(opts$seg) && nzchar(opts$seg) && file.exists(opts$seg)) {
  sg <- read_table(opts$seg)
  seg_info <- list(n_segments = nrow(sg), n_seg_samples = length(unique(as.character(sg[[1L]]))))
}

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  n_total_variants = nrow(df),
  n_nonsynonymous = nrow(maf_obj@data),
  n_silent = nrow(maf_obj@maf.silent),
  n_samples = length(maf_samples),
  n_mutated_genes = nrow(maftools::getGeneSummary(maf_obj)),
  has_vaf = has_vaf,
  median_vaf = if (has_vaf) round(stats::median(vaf, na.rm = TRUE), 4) else NULL,
  has_trinucleotide_context = has_ctx,
  clinical_overlap = clin_ov,
  seg_summary = seg_info
))
