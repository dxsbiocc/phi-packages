#!/usr/bin/env Rscript
# meth_merge.R — Two unified ingestion pipelines:
# (1) Illumina 450K/EPIC raw .idat directory via minfi (preprocessNoob / preprocessFunnorm /
#     preprocessQuantile + detectionP filtering + SNP drop + sex prediction), OR
# (2) Per-sample Bismark .cov(.gz) / MethylDackel .bedGraph(.gz) merging into unified
#     chr:pos x sample beta_matrix.tsv and coverage_matrix.tsv.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())

opts <- parse_cli(list(
  list(flag = "--inputs", dest = "inputs", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--norm", dest = "norm", type = "character", default = "noob"),
  list(flag = "--detp_cutoff", dest = "detp_cutoff", type = "double", default = 0.01),
  list(flag = "--drop_snps", dest = "drop_snps", type = "logical", default = TRUE),
  list(flag = "--min_cov", dest = "min_cov", type = "integer", default = 5L),
  list(flag = "--min_samples_frac", dest = "min_samples_frac", type = "double", default = 0.7),
  list(flag = "--allow_large_cohort", dest = "allow_large_cohort", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Process Illumina IDAT arrays (minfi) or merge Bismark/MethylDackel coverage reports")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# Detect Illumina IDAT mode if single directory containing .idat files
is_idat_mode <- (length(opts$inputs) == 1L && dir.exists(opts$inputs[[1L]]) &&
                 length(list.files(opts$inputs[[1L]], pattern = "_(Red|Grn)\\.idat(\\.gz)?$", recursive = TRUE, ignore.case = TRUE)) > 0L)

if (is_idat_mode) {
  require_pkg("minfi")
  idat_dir <- opts$inputs[[1L]]
  idat_files <- list.files(idat_dir, pattern = "_(Red|Grn)\\.idat(\\.gz)?$", recursive = TRUE, ignore.case = TRUE)
  n_est_samples <- ceiling(length(idat_files) / 2L)
  if (n_est_samples > 48L && !isTRUE(opts$allow_large_cohort)) {
    fail(paste0("Detected ~", n_est_samples, " Illumina IDAT samples (>48 local-host RAM limit for minfi RGChannelSet). ",
                "Process in smaller batches, pre-compute beta matrices on HPC/wrapper, or pass --allow_large_cohort true on a >=32 GB workstation."))
  }
  rgSet <- minfi::read.metharray.exp(base = idat_dir, recursive = TRUE, force = TRUE)
  detP <- minfi::detectionP(rgSet)
  norm_m <- tolower(trimws(opts$norm))
  gmSet <- if (norm_m == "funnorm") {
    minfi::preprocessFunnorm(rgSet)
  } else if (norm_m == "quantile") {
    minfi::preprocessQuantile(rgSet)
  } else {
    minfi::mapToGenome(minfi::ratioConvert(minfi::preprocessNoob(rgSet)))
  }
  rm(rgSet); gc(verbose = FALSE)

  # Detection P-value filtering (keep probes with detP < cutoff in >= min_samples_frac of samples)
  detP <- detP[rownames(gmSet), colnames(gmSet), drop = FALSE]
  keep_det <- rowMeans(detP < opts$detp_cutoff, na.rm = TRUE) >= opts$min_samples_frac
  rm(detP); gc(verbose = FALSE)
  gmSet <- gmSet[keep_det, ]

  if (opts$drop_snps) {
    gmSet <- tryCatch(minfi::dropLociWithSnps(gmSet), error = function(e) gmSet)
  }

  beta_mat <- minfi::getBeta(gmSet)
  sex_df <- tryCatch(as.data.frame(minfi::getSex(gmSet)), error = function(e) NULL)

  beta_df <- cbind(data.frame(probe_id = rownames(beta_mat), stringsAsFactors = FALSE), round(as.data.frame(beta_mat, check.names = FALSE), 5))
  beta_tsv <- file.path(opts$output_dir, "beta_matrix.tsv")
  write_tsv(beta_df, beta_tsv)

  # Export probe coordinates from GenomicRanges
  gr <- SummarizedExperiment::rowRanges(gmSet)
  coord_df <- data.frame(
    probe_id = names(gr),
    chrom = as.character(GenomicRanges::seqnames(gr)),
    pos = GenomicRanges::start(gr),
    stringsAsFactors = FALSE
  )
  coord_tsv <- file.path(opts$output_dir, "probe_coords.tsv")
  write_tsv(coord_df, coord_tsv)

  if (!is.null(sex_df)) {
    sex_df$sample <- rownames(sex_df)
    write_tsv(sex_df, file.path(opts$output_dir, "predicted_sex.tsv"))
  }

  art1 <- write_artifact(beta_tsv, "meth_merge", "Normalized Illumina Beta Matrix (minfi)", inputs = idat_dir,
                         parameters = list(norm = norm_m, detp_cutoff = opts$detp_cutoff, drop_snps = opts$drop_snps),
                         shape = list(rows = nrow(beta_mat), cols = ncol(beta_mat)))
  emit(list(
    mode = "illumina_idat_minfi",
    normalization = norm_m,
    n_probes_retained = nrow(beta_mat),
    n_samples = ncol(beta_mat),
    beta_matrix_tsv = normalizePath(beta_tsv, mustWork = FALSE),
    probe_coords_tsv = normalizePath(coord_tsv, mustWork = FALSE),
    artifacts = list(art1)
  ))
}

# Otherwise: Bismark .cov / MethylDackel .bedGraph merging via data.table
files <- character(0)
sample_names <- character(0)
for (item in opts$inputs) {
  if (dir.exists(item)) {
    found <- sort(list.files(item, pattern = "\\.(cov|bedGraph|bedgraph)(\\.gz)?$", full.names = TRUE))
    for (f in found) {
      files <- c(files, f)
      sample_names <- c(sample_names, sub("\\.(bismark\\.)?(cov|bedGraph|bedgraph)(\\.gz)?$", "", basename(f), ignore.case = TRUE))
    }
  } else if (grepl("=", item, fixed = TRUE)) {
    parts <- strsplit(item, "=", fixed = TRUE)[[1L]]
    sample_names <- c(sample_names, trimws(parts[[1L]]))
    files <- c(files, trimws(paste(parts[-1L], collapse = "=")))
  } else {
    files <- c(files, item)
    sample_names <- c(sample_names, sub("\\.(bismark\\.)?(cov|bedGraph|bedgraph)(\\.gz)?$", "", basename(item), ignore.case = TRUE))
  }
}
if (length(files) < 1L) fail("No Bismark .cov or MethylDackel .bedGraph files found.")
sample_names <- make.unique(sample_names)

min_cov <- max(1L, as.integer(opts$min_cov))
per_sample <- lapply(seq_along(files), function(i) {
  f <- files[[i]]
  if (!file.exists(f)) fail(paste0("Coverage file not found: ", f))
  dt <- data.table::fread(f, header = FALSE, skip = 0L, data.table = TRUE)
  # Skip track line if present
  if (grepl("^track", as.character(dt[[1L]][1L]), ignore.case = TRUE)) dt <- dt[-1L]
  if (ncol(dt) >= 6L) {
    meth <- suppressWarnings(as.numeric(dt[[5L]]))
    unmeth <- suppressWarnings(as.numeric(dt[[6L]]))
    cov <- meth + unmeth
    beta <- ifelse(cov >= min_cov, meth / cov, NA_real_)
  } else if (ncol(dt) >= 4L) {
    pct <- suppressWarnings(as.numeric(dt[[4L]]))
    beta <- if (max(pct, na.rm = TRUE) > 1.5) pct / 100 else pct
    cov <- rep(as.numeric(min_cov), nrow(dt))
  } else {
    fail(paste0("Unrecognized coverage file columns (<4): ", f))
  }
  key <- paste0(as.character(dt[[1L]]), ":", as.integer(dt[[2L]]))
  out <- data.table::data.table(cpg_id = key, beta = beta, cov = cov)
  out <- out[!is.na(beta) & cov >= min_cov]
  out[, .(beta = mean(beta), cov = sum(cov)), by = cpg_id]
})

# Union merge using data.table
all_keys <- unique(unlist(lapply(per_sample, function(d) d$cpg_id), use.names = FALSE))
beta_mat <- matrix(NA_real_, nrow = length(all_keys), ncol = length(files), dimnames = list(all_keys, sample_names))
cov_mat <- matrix(0, nrow = length(all_keys), ncol = length(files), dimnames = list(all_keys, sample_names))
for (i in seq_along(per_sample)) {
  d <- per_sample[[i]]
  idx <- match(d$cpg_id, all_keys)
  beta_mat[idx, i] <- d$beta
  cov_mat[idx, i] <- d$cov
}

keep <- rowMeans(!is.na(beta_mat)) >= opts$min_samples_frac
beta_mat <- beta_mat[keep, , drop = FALSE]
cov_mat <- cov_mat[keep, , drop = FALSE]
if (nrow(beta_mat) == 0L) fail("Zero CpGs passed min_cov and min_samples_frac filters.")

beta_tsv <- file.path(opts$output_dir, "beta_matrix.tsv")
cov_tsv <- file.path(opts$output_dir, "coverage_matrix.tsv")
write_tsv(cbind(data.frame(cpg_id = rownames(beta_mat), stringsAsFactors = FALSE), round(as.data.frame(beta_mat, check.names = FALSE), 5)), beta_tsv)
write_tsv(cbind(data.frame(cpg_id = rownames(cov_mat), stringsAsFactors = FALSE), as.data.frame(cov_mat, check.names = FALSE)), cov_tsv)

art1 <- write_artifact(beta_tsv, "meth_merge", "Merged CpG Beta Matrix", inputs = files,
                       parameters = list(min_cov = min_cov, min_samples_frac = opts$min_samples_frac),
                       shape = list(rows = nrow(beta_mat), cols = ncol(beta_mat)))
emit(list(
  mode = "bisulfite_coverage_merge",
  n_samples = ncol(beta_mat),
  n_cpgs_retained = nrow(beta_mat),
  beta_matrix_tsv = normalizePath(beta_tsv, mustWork = FALSE),
  coverage_matrix_tsv = normalizePath(cov_tsv, mustWork = FALSE),
  artifacts = list(art1)
))
