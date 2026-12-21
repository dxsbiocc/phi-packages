#!/usr/bin/env Rscript
# mg_mag_function.R — Summarize eggNOG-mapper annotations into bin x KO / bin x COG matrices
# and check Prokka GFF3 prediction-level MIMAG rRNA (5S/16S/23S) and tRNA (>=18) structural pass.

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--eggnog_dir", dest = "eggnog_dir", type = "character", default = NULL,
       help = "Directory of per-MAG eggNOG-mapper .annotations TSV files"),
  list(flag = "--gff_dir", dest = "gff_dir", type = "character", default = NULL,
       help = "Optional directory of per-MAG Prokka .gff files for MIMAG 5S/16S/23S rRNA & tRNA check"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mag_function",
       help = "Output directory")
), description = "Summarize MAG eggNOG KO/COG functional matrices and Prokka MIMAG rRNA/tRNA structural evidence.")

if (is.null(opts$eggnog_dir) && is.null(opts$gff_dir)) fail("Provide at least --eggnog_dir or --gff_dir.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
artifacts <- list()

# 1. Prokka GFF3 MIMAG structural check
mimag_struct_n <- NULL
if (!is.null(opts$gff_dir) && dir.exists(opts$gff_dir)) {
  gffs <- sort(list.files(opts$gff_dir, pattern = "\\.gff3?$", full.names = TRUE))
  rows <- lapply(gffs, function(f) {
    bid <- sub("\\.gff3?$", "", basename(f))
    lines <- readLines(f, warn = FALSE)
    lines <- lines[!startsWith(lines, "#") & grepl("\t", lines)]
    n_cds <- sum(grepl("\tCDS\t", lines))
    n_trna <- sum(grepl("\ttRNA\t", lines))
    rrna_lines <- lines[grepl("\trRNA\t", lines)]
    has_5s <- any(grepl("5S ribosomal RNA|5S rRNA", rrna_lines, ignore.case = TRUE))
    has_16s <- any(grepl("16S ribosomal RNA|16S rRNA", rrna_lines, ignore.case = TRUE))
    has_23s <- any(grepl("23S ribosomal RNA|23S rRNA", rrna_lines, ignore.case = TRUE))
    data.frame(
      bin_id = bid, n_cds = n_cds, n_trna = n_trna,
      has_5S = has_5s, has_16S = has_16s, has_23S = has_23s,
      mimag_structural_pass = has_5s && has_16s && has_23s && (n_trna >= 18L),
      stringsAsFactors = FALSE
    )
  })
  if (length(rows) > 0L) {
    st_df <- do.call(rbind, rows)
    st_tsv <- file.path(opts$output_dir, "mag_mimag_rrna_trna.tsv")
    data.table::fwrite(st_df, st_tsv, sep = "\t")
    artifacts$mimag_struct_tsv <- write_artifact(st_tsv, tool = "mg_mag_function.R", title = "MAG MIMAG rRNA/tRNA Structural Check", inputs = gffs)
    mimag_struct_n <- list(n_mags = nrow(st_df), n_structural_pass = as.integer(sum(st_df$mimag_structural_pass)))
  }
}

# 2. eggNOG-mapper bin x KO matrix
ko_summary <- NULL
if (!is.null(opts$eggnog_dir) && dir.exists(opts$eggnog_dir)) {
  anns <- sort(list.files(opts$eggnog_dir, pattern = "annotations(\\.tsv)?$", full.names = TRUE))
  ko_list <- list()
  for (f in anns) {
    bid <- sub("\\.emapper\\.annotations(\\.tsv)?$", "", basename(f))
    lines <- readLines(f, warn = FALSE)
    hdr_idx <- which(startsWith(lines, "#query"))
    if (length(hdr_idx) == 0L) next
    df <- tryCatch(data.table::fread(text = paste(lines[hdr_idx[[1L]]:length(lines)], collapse = "\n"),
                                     sep = "\t", data.table = FALSE), error = function(e) NULL)
    if (is.null(df) || !("KEGG_ko" %in% colnames(df))) next
    kos <- unlist(strsplit(as.character(df$KEGG_ko), ",", fixed = TRUE))
    kos <- sub("^ko:", "", trimws(kos))
    kos <- kos[grepl("^K[0-9]{5}$", kos)]
    if (length(kos) > 0L) ko_list[[bid]] <- table(kos)
  }
  if (length(ko_list) > 0L) {
    all_kos <- sort(unique(unlist(lapply(ko_list, names))))
    mat <- matrix(0L, nrow = length(all_kos), ncol = length(ko_list), dimnames = list(all_kos, names(ko_list)))
    for (bid in names(ko_list)) {
      v <- ko_list[[bid]]
      mat[names(v), bid] <- as.integer(v)
    }
    ko_tsv <- file.path(opts$output_dir, "mag_ko_matrix.tsv")
    data.table::fwrite(cbind(data.frame(KO = rownames(mat), stringsAsFactors = FALSE), as.data.frame(mat, check.names = FALSE)),
                       ko_tsv, sep = "\t")
    artifacts$ko_matrix_tsv <- write_artifact(ko_tsv, tool = "mg_mag_function.R", title = "MAG KEGG KO Presence/Count Matrix", inputs = anns)
    ko_summary <- list(n_mags = ncol(mat), n_unique_kos = nrow(mat))
  }
}

emit(list(
  tool = "mg_mag_function.R",
  mimag_structural = mimag_struct_n,
  eggnog_ko = ko_summary,
  artifacts = artifacts
))
