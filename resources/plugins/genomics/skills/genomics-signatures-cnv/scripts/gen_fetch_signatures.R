#!/usr/bin/env Rscript
# gen_fetch_signatures.R — Download, validate 96 canonical SBS channels, and cache
# official Sanger COSMIC v3.4 / v3.3.1 SBS96 mutational signature matrices.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())

opts <- parse_cli(list(
  list(flag = "--genome", dest = "genome", type = "character", default = "GRCh38"),
  list(flag = "--cosmic_version", dest = "cosmic_version", type = "character", default = "3.4"),
  list(flag = "--exclude_artifacts", dest = "exclude_artifacts", type = "logical", default = FALSE),
  list(flag = "--source_url", dest = "source_url", type = "character", default = NULL),
  list(flag = "--force", dest = "force", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Download and validate official COSMIC SBS96 reference signature matrix")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
url <- if (!is.null(opts$source_url) && nzchar(opts$source_url)) {
  opts$source_url
} else {
  paste0("https://cancer.sanger.ac.uk/signatures/documents/2123/COSMIC_v", opts$cosmic_version, "_SBS_", opts$genome, ".txt")
}

out_tsv <- file.path(opts$output_dir, paste0("COSMIC_v", opts$cosmic_version, "_SBS96_", opts$genome, ".tsv"))
if (!file.exists(out_tsv) || opts$force) {
  tmp <- tempfile(fileext = ".txt")
  utils::download.file(url, destfile = tmp, quiet = TRUE, mode = "wb")
  df <- read_table(tmp)
  if (nrow(df) != 96L) fail(paste0("Expected 96 SBS channels in COSMIC matrix, got ", nrow(df)))
  if (opts$exclude_artifacts) {
    art_sigs <- c("SBS27", "SBS43", paste0("SBS", 45:60), "SBS95")
    df <- df[, setdiff(colnames(df), art_sigs), drop = FALSE]
  }
  write_tsv(df, out_tsv)
}

df_final <- read_table(out_tsv)
art <- write_artifact(out_tsv, "gen_fetch_signatures", paste0("COSMIC v", opts$cosmic_version, " SBS96 Matrix (", opts$genome, ")"), inputs = character(0))

emit(list(
  genome = opts$genome,
  cosmic_version = opts$cosmic_version,
  n_channels = nrow(df_final),
  n_signatures = ncol(df_final) - 1L,
  output_tsv = normalizePath(out_tsv, mustWork = FALSE),
  artifacts = list(art)
))
