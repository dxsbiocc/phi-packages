#!/usr/bin/env Rscript
# mg_merge.R — Merge per-sample Kraken2/Bracken or MetaPhlAn/MPA reports into a taxa x sample matrix.

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input_dir", dest = "input_dir", type = "character", default = NULL,
       help = "Directory containing per-sample Kraken2/Bracken or MetaPhlAn reports"),
  list(flag = "--pattern", dest = "pattern", type = "character", default = "\\.(txt|tsv|report)$",
       help = "Regex filename pattern for reports"),
  list(flag = "--format", dest = "format", type = "character", default = "auto",
       help = "Report format: auto|kraken2|metaphlan"),
  list(flag = "--rank", dest = "rank", type = "character", default = "S",
       help = "Taxonomic rank to extract: D|K|P|C|O|F|G|S|T (T = MetaPhlAn SGB strain level)"),
  list(flag = "--value_col", dest = "value_col", type = "character", default = "clade_reads",
       help = "For Kraken2: clade_reads (counts) or pct (relative). Ignored for MetaPhlAn."),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/merged",
       help = "Output directory")
), description = "Merge Kraken2/Bracken or MetaPhlAn taxonomic reports into a taxa x sample matrix.")

if (is.null(opts$input_dir) || !dir.exists(opts$input_dir)) fail("--input_dir is required and must exist.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

files <- sort(list.files(opts$input_dir, pattern = opts$pattern, full.names = TRUE))
if (length(files) == 0L) fail(paste0("No report files matched in ", opts$input_dir))

rank_code <- toupper(trimws(opts$rank))
mpa_prefix <- switch(rank_code,
  D = "k__", K = "k__", P = "p__", C = "c__", O = "o__", F = "f__", G = "g__", S = "s__", T = "t__",
  fail(paste0("Unsupported rank '", opts$rank, "'. Use D|K|P|C|O|F|G|S|T."))
)

detect_fmt <- function(path) {
  lines <- readLines(path, n = 30L, warn = FALSE)
  if (any(grepl("k__|p__|s__|clade_name|#mpa", lines))) return("metaphlan")
  "kraken2"
}

fmt <- if (tolower(opts$format) == "auto") detect_fmt(files[[1L]]) else tolower(opts$format)

sample_vecs <- list()
for (f in files) {
  sname <- sub("\\.(kreport|kraken2|bracken|metaphlan|mpa|profile|report)?\\.(txt|tsv|report)$", "",
               basename(f), ignore.case = TRUE)
  if (fmt == "metaphlan") {
    lines <- readLines(f, warn = FALSE)
    lines <- lines[!startsWith(lines, "#") & nzchar(trimws(lines))]
    if (length(lines) == 0L) next
    parts <- strsplit(lines, "\t", fixed = TRUE)
    taxa_full <- vapply(parts, `[`, character(1L), 1L)
    vals <- suppressWarnings(as.numeric(vapply(parts, function(p) p[[length(p)]], character(1L))))
    # Keep rows whose terminal clade matches requested rank
    last_tok <- vapply(strsplit(taxa_full, "\\|"), function(x) tail(x, 1L), character(1L))
    keep <- startsWith(last_tok, mpa_prefix) & is.finite(vals)
    if (any(keep)) {
      t_names <- sub(paste0("^", mpa_prefix), "", last_tok[keep])
      sample_vecs[[sname]] <- tapply(vals[keep], t_names, sum, na.rm = TRUE)
    }
  } else if (fmt == "bracken") {
    # Standard 7-column Bracken output: name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads, new_est_reads, fraction_total_reads
    df <- tryCatch(data.table::fread(f, sep = "\t", header = TRUE, data.table = FALSE, quote = ""), error = function(e) NULL)
    if (is.null(df) || ncol(df) < 6L) next
    lc <- tolower(colnames(df))
    lvl_i <- match("taxonomy_lvl", lc)
    name_i <- match("name", lc)
    val_i <- if (tolower(opts$value_col) == "pct") match("fraction_total_reads", lc) else match("new_est_reads", lc)
    if (is.na(lvl_i)) lvl_i <- 3L
    if (is.na(name_i)) name_i <- 1L
    if (is.na(val_i)) val_i <- 6L
    rk <- toupper(trimws(as.character(df[[lvl_i]])))
    keep <- rk == rank_code
    if (any(keep)) {
      t_names <- trimws(as.character(df[[name_i]][keep]))
      vals <- suppressWarnings(as.numeric(df[[val_i]][keep]))
      ok <- is.finite(vals) & nzchar(t_names)
      if (any(ok)) sample_vecs[[sname]] <- tapply(vals[ok], t_names[ok], sum, na.rm = TRUE)
    }
  } else {
    # Standard 6-column Kraken2 report: pct, clade_reads, taxon_reads, rank, taxid, name
    df <- tryCatch(data.table::fread(f, sep = "\t", header = FALSE, data.table = FALSE, quote = ""), error = function(e) NULL)
    if (is.null(df) || ncol(df) < 6L) next
    rk <- toupper(trimws(as.character(df[[4L]])))
    keep <- rk == rank_code
    if (any(keep)) {
      t_names <- trimws(as.character(df[[6L]][keep]))
      vals <- if (tolower(opts$value_col) == "pct") as.numeric(df[[1L]][keep]) else as.numeric(df[[2L]][keep])
      ok <- is.finite(vals) & nzchar(t_names)
      sample_vecs[[sname]] <- tapply(vals[ok], t_names[ok], sum, na.rm = TRUE)
    }
  }
}

if (length(sample_vecs) == 0L) fail(paste0("No taxa extracted at rank '", rank_code, "' for format '", fmt, "'."))

all_taxa <- sort(unique(unlist(lapply(sample_vecs, names))))
mat <- matrix(0, nrow = length(all_taxa), ncol = length(sample_vecs),
              dimnames = list(all_taxa, names(sample_vecs)))
for (sn in names(sample_vecs)) {
  v <- sample_vecs[[sn]]
  mat[names(v), sn] <- as.numeric(v)
}

out_df <- cbind(data.frame(taxon = rownames(mat), stringsAsFactors = FALSE), as.data.frame(mat, check.names = FALSE))
out_tsv <- file.path(opts$output_dir, paste0("merged_", fmt, "_", rank_code, ".tsv"))
data.table::fwrite(out_df, out_tsv, sep = "\t")

art <- write_artifact(out_tsv, tool = "mg_merge.R",
                      title = paste0("Merged ", fmt, " Taxa Matrix (Rank ", rank_code, ")"),
                      inputs = files)

emit(list(
  tool = "mg_merge.R",
  format = fmt,
  rank = rank_code,
  value_kind = if (fmt == "metaphlan" || tolower(opts$value_col) == "pct") "relative" else "counts",
  n_samples = ncol(mat),
  n_taxa = nrow(mat),
  artifacts = list(merged_matrix_tsv = art)
))
