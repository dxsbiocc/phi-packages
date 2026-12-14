#!/usr/bin/env Rscript
# rna_tximport: Aggregate transcript-level Salmon (quant.sf) or kallisto (abundance.tsv)
# quantifications into gene-level counts, TPM, and effective lengths using tximport::tximport()
# and rtracklayer::import() for GTF/GFF3 tx2gene extraction.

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
    list(flag = "--quant_files", dest = "quant_files", type = "character", multiple = TRUE, help = "Paths to quant.sf or abundance.tsv files."),
    list(flag = "--quant_dir", dest = "quant_dir", type = "character", default = NULL, help = "Directory scanned recursively for quant.sf or abundance.tsv."),
    list(flag = "--sample_names", dest = "sample_names", type = "character", default = NULL, help = "Optional comma-separated sample names."),
    list(flag = "--tx2gene", dest = "tx2gene", type = "character", required = TRUE, help = "2-column tx2gene TSV/CSV or GTF/GFF3 file."),
    list(flag = "--gene_key", dest = "gene_key", type = "character", default = "gene_id", help = "GTF attribute for gene ID (gene_id | gene_name)."),
    list(flag = "--counts_from_abundance", dest = "counts_from_abundance", type = "character", default = "lengthScaledTPM", help = "lengthScaledTPM | scaledTPM | no"),
    list(flag = "--keep_version", dest = "keep_version", type = "logical", default = FALSE, help = "Retain .version suffixes on transcript IDs."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Aggregate Salmon/kallisto transcript quantifications to gene level via tximport."
)

# Resolve quant files
qfiles <- opts$quant_files
if (!is.null(opts$quant_dir) && nzchar(opts$quant_dir)) {
  if (!dir.exists(opts$quant_dir)) fail(paste("quant_dir not found:", opts$quant_dir))
  found <- c(
    list.files(opts$quant_dir, pattern = "^quant\\.sf(\\.gz)?$", recursive = TRUE, full.names = TRUE),
    list.files(opts$quant_dir, pattern = "^abundance\\.tsv(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  )
  qfiles <- unique(c(qfiles, sort(found)))
}
if (length(qfiles) == 0L) fail("Provide --quant_files or --quant_dir containing quant.sf / abundance.tsv files.")
for (f in qfiles) {
  if (!file.exists(f)) fail(paste("Quant file not found:", f))
}

# Detect format
hdr1 <- colnames(data.table::fread(qfiles[[1L]], nrows = 1L, data.table = FALSE))
quant_format <- if ("NumReads" %in% hdr1) {
  "salmon"
} else if ("est_counts" %in% hdr1) {
  "kallisto"
} else {
  fail(sprintf("Unrecognized quant file header in %s: %s", qfiles[[1L]], paste(hdr1, collapse = ", ")))
}

# Sample names
snames <- split_csv_arg(opts$sample_names)
if (length(snames) == 0L) {
  snames <- vapply(qfiles, function(f) basename(dirname(normalizePath(f, winslash = "/", mustWork = FALSE))), character(1L))
  if (any(duplicated(snames))) {
    snames <- make.unique(snames, sep = "_")
  }
} else if (length(snames) != length(qfiles)) {
  fail(sprintf("--sample_names length (%d) != number of quant files (%d).", length(snames), length(qfiles)))
}
names(qfiles) <- snames

strip_ver <- function(x) {
  if (isTRUE(opts$keep_version)) as.character(x) else sub("\\.[0-9]+$", "", as.character(x))
}

# Load tx2gene via rtracklayer for GTF/GFF3, or fread for 2-column table
tx2g_path <- opts$tx2gene
if (!file.exists(tx2g_path)) fail(paste("tx2gene file not found:", tx2g_path))
low_p <- tolower(tx2g_path)
if (grepl("\\.(gtf|gff|gff3)(\\.gz)?$", low_p)) {
  if (requireNamespace("rtracklayer", quietly = TRUE)) {
    gr <- suppressWarnings(rtracklayer::import(tx2g_path))
    m <- as.data.frame(S4Vectors::mcols(gr))
    if (!("transcript_id" %in% colnames(m))) fail("GTF/GFF3 does not contain transcript_id attributes.")
    gcol <- if (opts$gene_key %in% colnames(m)) opts$gene_key else "gene_id"
    if (!(gcol %in% colnames(m))) fail(sprintf("GTF/GFF3 missing '%s' attribute.", gcol))
    tx2gene <- unique(data.frame(
      TXNAME = strip_ver(m$transcript_id),
      GENEID = strip_ver(m[[gcol]]),
      stringsAsFactors = FALSE
    ))
    tx2gene <- tx2gene[!is.na(tx2gene$TXNAME) & nzchar(tx2gene$TXNAME) & !is.na(tx2gene$GENEID) & nzchar(tx2gene$GENEID), , drop = FALSE]
  } else {
    fail("rtracklayer is required to parse GTF/GFF3 files.")
  }
} else {
  raw_map <- read_table_auto(tx2g_path)
  if (ncol(raw_map) < 2L) fail("tx2gene table must have at least 2 columns (transcript_id, gene_id).")
  tx2gene <- unique(data.frame(
    TXNAME = strip_ver(raw_map[[1L]]),
    GENEID = strip_ver(raw_map[[2L]]),
    stringsAsFactors = FALSE
  ))
  tx2gene <- tx2gene[!is.na(tx2gene$TXNAME) & nzchar(tx2gene$TXNAME) & !is.na(tx2gene$GENEID) & nzchar(tx2gene$GENEID), , drop = FALSE]
}

# Measure transcript mapping rate
q1 <- data.table::fread(qfiles[[1L]], data.table = FALSE)
tx_col <- if (quant_format == "salmon") "Name" else "target_id"
tx_ids_all <- unique(strip_ver(q1[[tx_col]]))
n_tx_total <- length(tx_ids_all)
n_tx_mapped <- sum(tx_ids_all %in% tx2gene$TXNAME)
if (n_tx_mapped == 0L) fail("0 transcripts in quant files matched tx2gene; check --keep_version or annotation source.")
mapping_rate <- round(n_tx_mapped / max(n_tx_total, 1L), 4L)

# Run tximport::tximport()
if (requireNamespace("tximport", quietly = TRUE)) {
  txi <- suppressMessages(tximport::tximport(
    files = qfiles,
    type = quant_format,
    tx2gene = tx2gene,
    countsFromAbundance = opts$counts_from_abundance,
    ignoreTxVersion = !isTRUE(opts$keep_version),
    ignoreAfterBar = TRUE
  ))
  counts_mat <- txi$counts
  tpm_mat <- txi$abundance
  len_mat <- txi$length
  engine_used <- "tximport"
} else {
  # Exact Soneson et al. (2015) tximport equations when tximport pkg not yet installed locally
  info("tximport package not installed in local R; using exact Soneson et al. (2015) aggregation equations.")
  engine_used <- "tximport_soneson_fallback"
  map_dt <- data.table::data.table(tx = tx2gene$TXNAME, gene = tx2gene$GENEID)
  map_dt <- unique(map_dt, by = "tx")
  all_genes <- sort(unique(map_dt$gene[map_dt$tx %in% tx_ids_all]))
  counts_mat <- matrix(0, nrow = length(all_genes), ncol = length(qfiles), dimnames = list(all_genes, snames))
  tpm_mat <- matrix(0, nrow = length(all_genes), ncol = length(qfiles), dimnames = list(all_genes, snames))
  len_mat <- matrix(0, nrow = length(all_genes), ncol = length(qfiles), dimnames = list(all_genes, snames))

  for (idx in seq_along(qfiles)) {
    dt <- data.table::fread(qfiles[[idx]], data.table = FALSE)
    tx_v <- strip_ver(sub("\\|.*$", "", dt[[tx_col]]))
    cnt_v <- as.numeric(dt[[if (quant_format == "salmon") "NumReads" else "est_counts"]])
    tpm_v <- as.numeric(dt[[if (quant_format == "salmon") "TPM" else "tpm"]])
    len_v <- as.numeric(dt[[if (quant_format == "salmon") "EffectiveLength" else "eff_length"]])
    sub_dt <- data.table::data.table(tx = tx_v, cnt = cnt_v, tpm = tpm_v, len = len_v)
    merged <- merge(sub_dt, map_dt, by = "tx")
    agg <- merged[, .(
      cnt = sum(cnt, na.rm = TRUE),
      tpm = sum(tpm, na.rm = TRUE),
      eff_len = if (sum(tpm, na.rm = TRUE) > 0) sum(tpm * len, na.rm = TRUE) / sum(tpm, na.rm = TRUE) else mean(len, na.rm = TRUE)
    ), by = gene]
    m <- match(agg$gene, all_genes)
    counts_mat[m, idx] <- agg$cnt
    tpm_mat[m, idx] <- agg$tpm
    len_mat[m, idx] <- agg$eff_len
  }
  if (identical(opts$counts_from_abundance, "scaledTPM")) {
    col_tot <- colSums(counts_mat)
    tpm_tot <- colSums(tpm_mat)
    tpm_tot[tpm_tot <= 0] <- 1
    counts_mat <- sweep(tpm_mat, 2L, col_tot / tpm_tot, "*")
  } else if (identical(opts$counts_from_abundance, "lengthScaledTPM")) {
    avg_len <- rowMeans(len_mat, na.rm = TRUE)
    avg_len[!is.finite(avg_len) | avg_len <= 0] <- 1
    raw_tot <- colSums(counts_mat)
    scaled <- sweep(tpm_mat, 1L, avg_len, "*")
    sc_tot <- colSums(scaled)
    sc_tot[sc_tot <= 0] <- 1
    counts_mat <- sweep(scaled, 2L, raw_tot / sc_tot, "*")
  }
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_df <- cbind(data.frame(gene = rownames(counts_mat), stringsAsFactors = FALSE), as.data.frame(round(counts_mat, 3L), check.names = FALSE))
tpm_df <- cbind(data.frame(gene = rownames(tpm_mat), stringsAsFactors = FALSE), as.data.frame(round(tpm_mat, 4L), check.names = FALSE))
len_df <- cbind(data.frame(gene = rownames(len_mat), stringsAsFactors = FALSE), as.data.frame(round(len_mat, 2L), check.names = FALSE))

counts_tsv <- file.path(outdir, "gene_counts.tsv")
tpm_tsv <- file.path(outdir, "gene_tpm.tsv")
len_tsv <- file.path(outdir, "gene_effective_length.tsv")

write_tsv_utf8(counts_df, counts_tsv)
write_tsv_utf8(tpm_df, tpm_tsv)
write_tsv_utf8(len_df, len_tsv)

inputs_used <- c(qfiles, opts$tx2gene)
params_used <- list(
  quant_format = quant_format,
  counts_from_abundance = opts$counts_from_abundance,
  gene_key = opts$gene_key,
  keep_version = isTRUE(opts$keep_version),
  engine = engine_used
)

artifacts <- list(
  write_artifact(counts_tsv, "rna_tximport", "Gene-level count matrix (tximport)", inputs = inputs_used, parameters = params_used, shape = dim(counts_df)),
  write_artifact(tpm_tsv, "rna_tximport", "Gene-level TPM matrix (tximport)", inputs = inputs_used, parameters = params_used, shape = dim(tpm_df)),
  write_artifact(len_tsv, "rna_tximport", "Gene-level effective length matrix (tximport)", inputs = inputs_used, parameters = params_used, shape = dim(len_df))
)

emit(list(
  tool = "rna_tximport",
  engine = engine_used,
  quant_format = quant_format,
  n_samples = as.integer(length(qfiles)),
  samples = as.list(snames),
  n_transcripts_total = as.integer(n_tx_total),
  n_transcripts_mapped = as.integer(n_tx_mapped),
  mapping_rate = mapping_rate,
  n_genes = as.integer(nrow(counts_mat)),
  counts_from_abundance = opts$counts_from_abundance,
  gene_key = opts$gene_key,
  outputs = list(
    gene_counts = counts_tsv,
    gene_tpm = tpm_tsv,
    gene_effective_length = len_tsv
  ),
  artifacts = artifacts
))
