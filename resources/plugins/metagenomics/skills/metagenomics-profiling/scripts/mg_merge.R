#!/usr/bin/env Rscript
# mg_merge.R — Merge per-sample Kraken2/Bracken or MetaPhlAn/MPA reports—or extract/roll up
# a TaxPasta standardized multi-sample table—into a clean taxa x sample matrix.

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input_dir", dest = "input_dir", type = "character", default = NULL,
       help = "Directory containing per-sample Kraken2/Bracken or MetaPhlAn reports or TaxPasta tables (or path to a single TaxPasta file)"),
  list(flag = "--pattern", dest = "pattern", type = "character", default = "\\.(txt|tsv|csv|report)$",
       help = "Regex filename pattern for reports"),
  list(flag = "--format", dest = "format", type = "character", default = "auto",
       help = "Report format: auto|kraken2|bracken|metaphlan|taxpasta"),
  list(flag = "--rank", dest = "rank", type = "character", default = "S",
       help = "Taxonomic rank to extract: D|K|P|C|O|F|G|S|T (T = MetaPhlAn SGB / strain level)"),
  list(flag = "--value_col", dest = "value_col", type = "character", default = "clade_reads",
       help = "For Kraken2/Bracken: clade_reads (counts) or pct (relative). Ignored for MetaPhlAn/TaxPasta."),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/merged",
       help = "Output directory")
), description = "Merge Kraken2/Bracken, MetaPhlAn, or TaxPasta taxonomic tables into a taxa x sample matrix.")

if (is.null(opts$input_dir) || !file.exists(opts$input_dir)) {
  fail("--input_dir is required and must exist (directory or single TaxPasta table).")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

if (dir.exists(opts$input_dir)) {
  files <- sort(list.files(opts$input_dir, pattern = opts$pattern, full.names = TRUE))
  files <- files[!dir.exists(files)]
} else {
  files <- opts$input_dir
}
if (length(files) == 0L) fail(paste0("No report files matched in ", opts$input_dir))

rank_code <- toupper(trimws(opts$rank))
mpa_prefix <- switch(rank_code,
  D = "k__", K = "k__", P = "p__", C = "c__", O = "o__", F = "f__", G = "g__", S = "s__", T = "t__",
  fail(paste0("Unsupported rank '", opts$rank, "'. Use D|K|P|C|O|F|G|S|T."))
)
taxpasta_rank_names <- switch(rank_code,
  D = c("superkingdom", "domain", "d"),
  K = c("kingdom", "superkingdom", "domain", "k", "d"),
  P = c("phylum", "p"),
  C = c("class", "c"),
  O = c("order", "o"),
  F = c("family", "f"),
  G = c("genus", "g"),
  S = c("species", "s"),
  T = c("strain", "subspecies", "t")
)

detect_fmt <- function(path) {
  lines <- readLines(path, n = 30L, warn = FALSE)
  non_empty <- lines[nzchar(trimws(lines))]
  if (length(non_empty) > 0L) {
    first_hdr <- tolower(trimws(strsplit(non_empty[[1L]], "[\t,]")[[1L]]))
    if (length(first_hdr) >= 2L && identical(first_hdr[[1L]], "taxonomy_id")) return("taxpasta")
    if (all(c("name", "taxonomy_id", "taxonomy_lvl") %in% first_hdr)) return("bracken")
  }
  if (any(grepl("k__|p__|s__|clade_name|#mpa", lines))) return("metaphlan")
  "kraken2"
}

file_fmts <- vapply(files, detect_fmt, character(1L))
fmt <- if (tolower(opts$format) == "auto") {
  if (any(file_fmts == "taxpasta")) "taxpasta"
  else if (rank_code == "S" && any(file_fmts == "bracken")) "bracken"
  else file_fmts[[1L]]
} else {
  tolower(opts$format)
}

extract_taxpasta_matrix <- function(tp_file) {
  df <- read_table_auto(tp_file)
  cnames_lc <- tolower(trimws(colnames(df)))
  if (!identical(cnames_lc[[1L]], "taxonomy_id")) {
    fail(paste0("TaxPasta input must start with 'taxonomy_id' column: ", tp_file))
  }
  meta_mask <- cnames_lc %in% TAXPASTA_META_COLS
  first_sample_idx <- which(!meta_mask)
  if (length(first_sample_idx) == 0L) fail("TaxPasta table has no sample columns.")

  meta_cols <- cnames_lc[seq_len(first_sample_idx[[1L]] - 1L)]
  rank_idx <- match("rank", meta_cols)
  name_idx <- match("name", meta_cols)
  lin_idx <- match("lineage", meta_cols)
  id_lin_idx <- match("id_lineage", meta_cols)
  rk_lin_idx <- match("rank_lineage", meta_cols)

  sub_all <- df[, seq.int(first_sample_idx[[1L]], ncol(df)), drop = FALSE]
  mat_all <- vapply(sub_all, function(x) suppressWarnings(as.numeric(x)), numeric(nrow(sub_all)))
  if (is.null(dim(mat_all))) mat_all <- matrix(mat_all, nrow = nrow(sub_all), ncol = ncol(sub_all))
  mat_all[!is.finite(mat_all)] <- 0
  clean_cols <- make.unique(normalize_profiler_sample_ids(colnames(sub_all), context_path = tp_file))
  colnames(mat_all) <- clean_cols

  tax_ids_all <- trimws(as.character(df[[1L]]))
  names_all <- if (!is.na(name_idx)) trimws(as.character(df[[name_idx]])) else tax_ids_all
  labels_all <- ifelse(nzchar(names_all) & !is.na(names_all), names_all, tax_ids_all)

  if (is.na(rank_idx)) {
    keep <- !tax_ids_all %in% c("0", "-1", "")
    mat <- mat_all[keep, , drop = FALSE]
    rownames(mat) <- make.unique(labels_all[keep])
    return(mat)
  }

  rk_all <- tolower(trimws(as.character(df[[rank_idx]])))
  target_rows <- which(rk_all %in% taxpasta_rank_names)

  # Case 1: Target rank rows exist in the TaxPasta table.
  # Roll up descendant direct-assigned reads via id_lineage / lineage when non-cumulative.
  if (length(target_rows) > 0L) {
    mat <- mat_all[target_rows, , drop = FALSE]
    target_labels <- make.unique(labels_all[target_rows])
    rownames(mat) <- target_labels

    if (!is.na(id_lin_idx) || !is.na(lin_idx)) {
      non_target_rows <- setdiff(which(!tax_ids_all %in% c("0", "-1", "")), target_rows)
      mapped_target_pos <- integer(length(non_target_rows))
      if (length(non_target_rows) > 0L) {
        if (!is.na(id_lin_idx)) {
          target_tid_map <- setNames(seq_along(target_rows), tax_ids_all[target_rows])
          id_lins <- as.character(df[[id_lin_idx]][non_target_rows])
          for (k in seq_along(non_target_rows)) {
            toks <- trimws(strsplit(id_lins[[k]], ";", fixed = TRUE)[[1L]])
            hits <- toks[toks %in% names(target_tid_map)]
            if (length(hits) > 0L) mapped_target_pos[[k]] <- target_tid_map[[tail(hits, 1L)]]
          }
        } else {
          target_nm_map <- setNames(seq_along(target_rows), labels_all[target_rows])
          lins <- as.character(df[[lin_idx]][non_target_rows])
          for (k in seq_along(non_target_rows)) {
            toks <- trimws(strsplit(lins[[k]], ";", fixed = TRUE)[[1L]])
            hits <- toks[toks %in% names(target_nm_map)]
            if (length(hits) > 0L) mapped_target_pos[[k]] <- target_nm_map[[tail(hits, 1L)]]
          }
        }
      }
      desc_mask <- mapped_target_pos > 0L
      if (any(desc_mask)) {
        desc_rows <- non_target_rows[desc_mask]
        desc_targets <- mapped_target_pos[desc_mask]
        parents_with_desc <- unique(desc_targets)
        sum_parents <- sum(mat[parents_with_desc, , drop = FALSE])
        desc_totals <- rowSums(mat_all[desc_rows, , drop = FALSE])
        desc_ranks <- rk_all[desc_rows]
        named_mask <- nzchar(desc_ranks) & !desc_ranks %in% c("no rank", "unclassified", "root")
        if (any(named_mask)) {
          rank_sums <- tapply(desc_totals[named_mask], desc_ranks[named_mask], sum)
          ref_desc_sum <- max(as.numeric(rank_sums))
        } else {
          ref_desc_sum <- sum(desc_totals)
        }
        if (ref_desc_sum > 0 && sum_parents < 0.99 * ref_desc_sum) {
          for (k in seq_along(desc_rows)) {
            t_pos <- desc_targets[[k]]
            mat[t_pos, ] <- mat[t_pos, ] + mat_all[desc_rows[[k]], ]
          }
        }
      }
    }
    return(mat)
  }

  # Case 2: Species-only TaxPasta table (e.g. Bracken) requested at higher rank (G/F/O/C/P/K/D)
  if (!is.na(lin_idx)) {
    lins <- as.character(df[[lin_idx]])
    inferred_clade <- rep("", nrow(df))
    if (!is.na(rk_lin_idx)) {
      rk_lins <- as.character(df[[rk_lin_idx]])
      for (i in seq_len(nrow(df))) {
        ltoks <- trimws(strsplit(lins[[i]], ";", fixed = TRUE)[[1L]])
        rtoks <- tolower(trimws(strsplit(rk_lins[[i]], ";", fixed = TRUE)[[1L]]))
        n_pair <- min(length(ltoks), length(rtoks))
        if (n_pair > 0L) {
          hit <- which(rtoks[seq_len(n_pair)] %in% taxpasta_rank_names)
          if (length(hit) > 0L) inferred_clade[[i]] <- ltoks[[tail(hit, 1L)]]
        }
      }
    } else if (rank_code == "G") {
      sp_rows <- which(rk_all %in% c("species", "s"))
      for (i in sp_rows) {
        ltoks <- trimws(strsplit(lins[[i]], ";", fixed = TRUE)[[1L]])
        if (length(ltoks) >= 2L) inferred_clade[[i]] <- ltoks[[length(ltoks) - 1L]]
      }
    }
    keep <- nzchar(inferred_clade)
    if (any(keep)) {
      grp <- inferred_clade[keep]
      uniq_grp <- sort(unique(grp))
      mat <- matrix(0, nrow = length(uniq_grp), ncol = ncol(mat_all),
                    dimnames = list(uniq_grp, clean_cols))
      for (g in uniq_grp) {
        mat[g, ] <- colSums(mat_all[keep, , drop = FALSE][grp == g, , drop = FALSE])
      }
      return(mat)
    }
  }

  NULL
}

if (fmt == "taxpasta") {
  tp_files <- files[file_fmts == "taxpasta"]
  if (length(tp_files) == 0L) tp_files <- files
  if (length(tp_files) > 1L) {
    bn_tp <- tolower(basename(tp_files))
    is_br <- startsWith(bn_tp, "bracken_")
    is_k2_pure <- !is_br & !grepl("-bracken\\.(tsv|csv)$", bn_tp)
    ordered_tp <- if (rank_code %in% c("S", "G")) {
      c(tp_files[is_br], tp_files[is_k2_pure], tp_files[!is_br & !is_k2_pure])
    } else {
      c(tp_files[is_k2_pure], tp_files[!is_br & !is_k2_pure], tp_files[is_br])
    }
    tp_files <- unique(ordered_tp)
  }
  chosen_tp <- NULL
  mat <- NULL
  for (cand in tp_files) {
    cand_mat <- extract_taxpasta_matrix(cand)
    if (!is.null(cand_mat) && nrow(cand_mat) > 0L) {
      chosen_tp <- cand
      mat <- cand_mat
      break
    }
  }
  if (is.null(mat)) {
    fail(paste0("No rows matched or rolled up to rank '", rank_code, "' in TaxPasta input ", paste(basename(tp_files), collapse = ", ")))
  }
  if (length(tp_files) > 1L) {
    info("Multiple TaxPasta tables matched; selected ", basename(chosen_tp),
         " for rank ", rank_code, " (use --pattern to select another table).")
  }

  out_df <- cbind(data.frame(taxon = rownames(mat), stringsAsFactors = FALSE), as.data.frame(mat, check.names = FALSE))
  out_tsv <- file.path(opts$output_dir, paste0("merged_taxpasta_", rank_code, ".tsv"))
  data.table::fwrite(out_df, out_tsv, sep = "\t")
  art <- write_artifact(out_tsv, tool = "mg_merge.R",
                        title = paste0("Standardized TaxPasta Taxa Matrix (Rank ", rank_code, ")"),
                        inputs = chosen_tp)
  emit(list(
    tool = "mg_merge.R",
    format = "taxpasta",
    source_table = basename(chosen_tp),
    rank = rank_code,
    value_kind = infer_value_kind(mat),
    n_samples = ncol(mat),
    n_taxa = nrow(mat),
    artifacts = list(merged_matrix_tsv = art)
  ))
}

if (fmt != "taxpasta" && all(file_fmts == "taxpasta")) {
  fail(paste0("Input file(s) are standardized TaxPasta tables, not '", fmt,
              "'. Re-run with --format taxpasta or --format auto."))
}
per_sample_mask <- !grepl("_combined_reports\\.(txt|tsv)$", basename(files), ignore.case = TRUE)
if (any(per_sample_mask)) {
  files <- files[per_sample_mask]
  file_fmts <- file_fmts[per_sample_mask]
}
if (fmt == "bracken" && any(file_fmts == "bracken")) {
  files <- files[file_fmts == "bracken"]
} else if (fmt == "kraken2" && any(file_fmts == "kraken2")) {
  files <- files[file_fmts == "kraken2"]
}

clean_snames <- make.unique(normalize_profiler_sample_ids(basename(files), context_path = opts$input_dir))
sample_vecs <- list()
for (idx in seq_along(files)) {
  f <- files[[idx]]
  sname <- clean_snames[[idx]]
  if (fmt == "metaphlan") {
    lines <- readLines(f, warn = FALSE)
    lines <- lines[!startsWith(lines, "#") & nzchar(trimws(lines))]
    if (length(lines) == 0L) next
    parts <- strsplit(lines, "\t", fixed = TRUE)
    taxa_full <- vapply(parts, `[`, character(1L), 1L)
    vals <- suppressWarnings(as.numeric(vapply(parts, function(p) p[[length(p)]], character(1L))))
    last_tok <- vapply(strsplit(taxa_full, "\\|"), function(x) tail(x, 1L), character(1L))
    keep <- startsWith(last_tok, mpa_prefix) & is.finite(vals)
    if (any(keep)) {
      t_names <- sub(paste0("^", mpa_prefix), "", last_tok[keep])
      sample_vecs[[sname]] <- tapply(vals[keep], t_names, sum, na.rm = TRUE)
    }
  } else if (fmt == "bracken") {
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
    df <- tryCatch(data.table::fread(f, sep = "\t", header = FALSE, data.table = FALSE, quote = ""), error = function(e) NULL)
    if (is.null(df) || ncol(df) < 6L) next
    rk <- toupper(trimws(as.character(df[[4L]])))
    keep <- rk == rank_code
    if (any(keep)) {
      t_names <- trimws(as.character(df[[6L]][keep]))
      vals <- if (tolower(opts$value_col) == "pct") as.numeric(df[[1L]][keep]) else as.numeric(df[[2L]][keep])
      ok <- is.finite(vals) & nzchar(t_names)
      if (any(ok)) sample_vecs[[sname]] <- tapply(vals[ok], t_names[ok], sum, na.rm = TRUE)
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
