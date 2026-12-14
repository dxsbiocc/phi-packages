#!/usr/bin/env Rscript
# MS/MS spectral library matching (MSI Level 2): parses MSP & MGF query/library files,
# gates on precursor m/z ppm, computes sqrt-intensity greedy cosine similarity, and plots top mirror spectrum.

suppressPackageStartupMessages({
  library(ggplot2)
})

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--query", dest = "query", type = "character", required = TRUE,
       help = "Query MS2 spectra file (.mgf or .msp)"),
  list(flag = "--library", dest = "library", type = "character", required = TRUE,
       help = "Reference MS2 spectral library file (.msp or .mgf, e.g. MassBank/MoNA/GNPS)"),
  list(flag = "--precursor_ppm", dest = "precursor_ppm", type = "double", default = 10.0,
       help = "Precursor m/z tolerance in ppm (default 10)"),
  list(flag = "--frag_ppm", dest = "frag_ppm", type = "double", default = 20.0,
       help = "Fragment m/z tolerance in ppm (default 20)"),
  list(flag = "--min_score", dest = "min_score", type = "double", default = 0.70,
       help = "Minimum sqrt-intensity cosine similarity score (default 0.70)"),
  list(flag = "--min_matched_peaks", dest = "min_matched_peaks", type = "integer", default = 3L,
       help = "Minimum number of matched fragment peaks (default 3)"),
  list(flag = "--top_hits", dest = "top_hits", type = "integer", default = 3L,
       help = "Maximum top library hits retained per query spectrum (default 3)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for ms2_matches.tsv and mirror plot")
), description = "Match query MS2 spectra against an MSP/MGF reference library (MSI Level 2)")

parse_mgf <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  specs <- list()
  in_block <- FALSE
  meta <- list()
  mz_v <- numeric(0); int_v <- numeric(0)
  for (ln in lines) {
    s <- trimws(ln)
    if (!nzchar(s) || startsWith(s, "#")) next
    if (toupper(s) == "BEGIN IONS") {
      in_block <- TRUE
      meta <- list()
      mz_v <- numeric(0); int_v <- numeric(0)
      next
    }
    if (toupper(s) == "END IONS") {
      if (in_block && length(mz_v) > 0L) {
        pmz <- suppressWarnings(as.numeric(strsplit(meta$PEPMASS %||% "", "\\s+")[[1L]][[1L]]))
        specs[[length(specs) + 1L]] <- list(
          id = meta$FEATURE_ID %||% meta$TITLE %||% meta$SCANS %||% sprintf("Q%05d", length(specs) + 1L),
          name = meta$NAME %||% meta$TITLE %||% meta$FEATURE_ID %||% sprintf("Spec%05d", length(specs) + 1L),
          precursor_mz = pmz,
          adduct = meta$ADDUCT %||% meta$PRECURSORTYPE %||% "",
          inchikey = meta$INCHIKEY %||% "",
          mz = mz_v,
          intensity = int_v
        )
      }
      in_block <- FALSE
      next
    }
    if (!in_block) next
    if (grepl("=", s, fixed = TRUE)) {
      eq <- regexpr("=", s, fixed = TRUE)[[1L]]
      k <- toupper(trimws(substr(s, 1L, eq - 1L)))
      v <- trimws(substr(s, eq + 1L, nchar(s)))
      meta[[k]] <- v
    } else {
      parts <- strsplit(s, "\\s+")[[1L]]
      if (length(parts) >= 2L) {
        m <- suppressWarnings(as.numeric(parts[[1L]]))
        iv <- suppressWarnings(as.numeric(parts[[2L]]))
        if (is.finite(m) && is.finite(iv) && iv > 0) {
          mz_v <- c(mz_v, m)
          int_v <- c(int_v, iv)
        }
      }
    }
  }
  specs
}

parse_msp <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  specs <- list()
  meta <- list()
  mz_v <- numeric(0); int_v <- numeric(0)
  in_peaks <- FALSE

  flush_spec <- function() {
    if (length(mz_v) > 0L) {
      pmz_raw <- meta$PRECURSORMZ %||% meta$PRECURSOR_MZ %||% meta$EXACTMASS %||% meta$MW %||% ""
      pmz <- suppressWarnings(as.numeric(strsplit(pmz_raw, "\\s+")[[1L]][[1L]]))
      specs[[length(specs) + 1L]] <<- list(
        id = meta$DB_ID %||% meta$ACCESSION %||% meta$NAME %||% sprintf("L%05d", length(specs) + 1L),
        name = meta$NAME %||% sprintf("Lib%05d", length(specs) + 1L),
        precursor_mz = pmz,
        adduct = meta$PRECURSORTYPE %||% meta$ADDUCT %||% "",
        inchikey = meta$INCHIKEY %||% "",
        mz = mz_v,
        intensity = int_v
      )
    }
    meta <<- list(); mz_v <<- numeric(0); int_v <<- numeric(0); in_peaks <<- FALSE
  }

  for (ln in lines) {
    s <- trimws(ln)
    if (!nzchar(s)) {
      if (length(mz_v) > 0L) flush_spec()
      next
    }
    if (grepl("^Name:", s, ignore.case = TRUE) && (length(mz_v) > 0L || length(meta) > 0L)) {
      flush_spec()
    }
    if (!in_peaks && grepl(":", s, fixed = TRUE) && !grepl("^[0-9]", s)) {
      col_pos <- regexpr(":", s, fixed = TRUE)[[1L]]
      k <- toupper(gsub("[^A-Za-z0-9_]", "", substr(s, 1L, col_pos - 1L)))
      v <- trimws(substr(s, col_pos + 1L, nchar(s)))
      meta[[k]] <- v
      if (k %in% c("NUMPEAKS", "NUM_PEAKS")) in_peaks <- TRUE
    } else {
      # Peak line (supports "mz int" or semicolon-separated "mz int; mz int")
      chunks <- unlist(strsplit(s, ";", fixed = TRUE), use.names = FALSE)
      for (ch in chunks) {
        parts <- strsplit(trimws(ch), "\\s+")[[1L]]
        if (length(parts) >= 2L) {
          m <- suppressWarnings(as.numeric(parts[[1L]]))
          iv <- suppressWarnings(as.numeric(parts[[2L]]))
          if (is.finite(m) && is.finite(iv) && iv > 0) {
            mz_v <- c(mz_v, m)
            int_v <- c(int_v, iv)
          }
        }
      }
    }
  }
  flush_spec()
  specs
}

read_spectra_auto <- function(path) {
  if (!file.exists(path)) fail(paste("Spectra file not found:", path))
  head_lines <- readLines(path, n = 40L, warn = FALSE, encoding = "UTF-8")
  if (tolower(tools::file_ext(path)) == "mgf" || any(grepl("^BEGIN IONS", head_lines))) {
    parse_mgf(path)
  } else {
    parse_msp(path)
  }
}

cosine_score_greedy <- function(qmz, qint, lmz, lint, frag_ppm) {
  if (length(qmz) == 0L || length(lmz) == 0L) return(list(score = 0, n_matched = 0L))
  qw <- sqrt(qint / max(qint))
  lw <- sqrt(lint / max(lint))
  qnorm <- sqrt(sum(qw^2))
  lnorm <- sqrt(sum(lw^2))
  if (qnorm <= 0 || lnorm <= 0) return(list(score = 0, n_matched = 0L))

  # Collect all candidate peak pairs within frag_ppm
  pairs_q <- integer(0); pairs_l <- integer(0); pairs_w <- numeric(0)
  for (i in seq_along(qmz)) {
    tol <- max(0.002, qmz[[i]] * frag_ppm * 1e-6)
    hits <- which(abs(lmz - qmz[[i]]) <= tol)
    if (length(hits) > 0L) {
      pairs_q <- c(pairs_q, rep(i, length(hits)))
      pairs_l <- c(pairs_l, hits)
      pairs_w <- c(pairs_w, qw[[i]] * lw[hits])
    }
  }
  if (length(pairs_w) == 0L) return(list(score = 0, n_matched = 0L))

  # Greedy 1-to-1 matching by highest weight product
  ord <- order(-pairs_w)
  used_q <- logical(length(qmz))
  used_l <- logical(length(lmz))
  dot <- 0.0
  n_m <- 0L
  for (k in ord) {
    qi <- pairs_q[[k]]; li <- pairs_l[[k]]
    if (!used_q[[qi]] && !used_l[[li]]) {
      used_q[[qi]] <- TRUE
      used_l[[li]] <- TRUE
      dot <- dot + pairs_w[[k]]
      n_m <- n_m + 1L
    }
  }
  list(score = dot / (qnorm * lnorm), n_matched = n_m)
}

queries <- read_spectra_auto(opts$query)
library_specs <- read_spectra_auto(opts$library)
if (length(queries) == 0L) fail(sprintf("No valid spectra parsed from query file: %s", opts$query))
if (length(library_specs) == 0L) fail(sprintf("No valid spectra parsed from library file: %s", opts$library))

lib_pmz <- vapply(library_specs, function(s) s$precursor_mz %||% NA_real_, numeric(1))

hits_list <- list()
best_pair <- NULL
best_score <- -1

for (qi in seq_along(queries)) {
  q <- queries[[qi]]
  qpmz <- q$precursor_mz
  cand_idx <- if (is.finite(qpmz)) {
    tol <- max(0.002, qpmz * opts$precursor_ppm * 1e-6)
    which(is.finite(lib_pmz) & abs(lib_pmz - qpmz) <= tol)
  } else {
    seq_along(library_specs)
  }
  if (length(cand_idx) == 0L) next

  q_hits <- list()
  for (li in cand_idx) {
    l <- library_specs[[li]]
    sc <- cosine_score_greedy(q$mz, q$intensity, l$mz, l$intensity, opts$frag_ppm)
    if (sc$score >= opts$min_score && sc$n_matched >= opts$min_matched_peaks) {
      ppm_err <- if (is.finite(qpmz) && is.finite(l$precursor_mz)) (qpmz - l$precursor_mz) / l$precursor_mz * 1e6 else NA_real_
      q_hits[[length(q_hits) + 1L]] <- data.frame(
        query_id = q$id,
        query_precursor_mz = round(qpmz, 6),
        library_id = l$id,
        library_name = l$name,
        library_adduct = l$adduct,
        inchikey = l$inchikey,
        precursor_ppm_error = round(ppm_err, 3),
        cosine_score = round(sc$score, 4),
        matched_peaks = as.integer(sc$n_matched),
        msi_level = "Level 2 (MS2 spectral library match)",
        stringsAsFactors = FALSE
      )
      if (sc$score > best_score) {
        best_score <- sc$score
        best_pair <- list(query = q, lib = l, score = sc$score, n_matched = sc$n_matched)
      }
    }
  }
  if (length(q_hits) > 0L) {
    qdf <- do.call(rbind, q_hits)
    qdf <- qdf[order(-qdf$cosine_score, -qdf$matched_peaks), , drop = FALSE]
    hits_list[[length(hits_list) + 1L]] <- head(qdf, max(1L, as.integer(opts$top_hits)))
  }
}

out_df <- if (length(hits_list) > 0L) {
  d <- do.call(rbind, hits_list)
  rownames(d) <- NULL
  d
} else {
  data.frame(
    query_id = character(0), query_precursor_mz = numeric(0),
    library_id = character(0), library_name = character(0),
    library_adduct = character(0), inchikey = character(0),
    precursor_ppm_error = numeric(0), cosine_score = numeric(0),
    matched_peaks = integer(0), msi_level = character(0),
    stringsAsFactors = FALSE
  )
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(opts$output_dir, "ms2_matches.tsv")
write_tsv_utf8(out_df, out_path)

artifacts <- list(
  ms2_matches = write_artifact(
    out_path, tool = "mb_ms2_match", title = "MS2 spectral library matches (MSI Level 2)",
    inputs = c(opts$query, opts$library),
    parameters = list(precursor_ppm = opts$precursor_ppm, frag_ppm = opts$frag_ppm,
                      min_score = opts$min_score, min_matched_peaks = opts$min_matched_peaks),
    shape = list(rows = nrow(out_df), cols = ncol(out_df))
  )
)

# Mirror plot of highest-scoring MS2 match
if (!is.null(best_pair)) {
  q <- best_pair$query; l <- best_pair$lib
  q_df <- data.frame(mz = q$mz, rel_int = q$intensity / max(q$intensity) * 100, source = "Query")
  l_df <- data.frame(mz = l$mz, rel_int = -l$intensity / max(l$intensity) * 100, source = "Library")
  mdf <- rbind(q_df, l_df)
  mirror_path <- file.path(opts$output_dir, "ms2_top_mirror.png")
  p <- ggplot(mdf, aes(x = mz, xend = mz, y = 0, yend = rel_int, colour = source)) +
    geom_segment(linewidth = 0.7) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
    scale_colour_manual(values = c(Query = "#1d6996", Library = "#cc503e")) +
    labs(
      title = sprintf("Top MS2 Mirror Match: %s vs %s", q$id, l$name),
      subtitle = sprintf("Cosine = %.3f | Matched peaks = %d | MSI Level 2", best_pair$score, best_pair$n_matched),
      x = "m/z", y = "Relative Intensity (%)", colour = "Spectrum"
    ) +
    theme_phi(base_size = 11)
  save_ggplot(p, mirror_path, width = 7.5, height = 5.0)
  artifacts$mirror_plot <- write_artifact(mirror_path, tool = "mb_ms2_match", title = "Top MS2 mirror spectrum plot", inputs = c(opts$query, opts$library))
}

emit(list(
  tool = "mb_ms2_match",
  n_queries = length(queries),
  n_library_spectra = length(library_specs),
  n_queries_matched = length(unique(out_df$query_id)),
  n_total_hits = nrow(out_df),
  top_cosine_score = if (nrow(out_df) > 0L) max(out_df$cosine_score) else NULL,
  msi_caveat = "MS2 spectral library matching provides MSI Level 2 putative identifications; Level 1 requires orthogonal RT + MS2 confirmation against an authentic reference standard.",
  artifacts = artifacts
))
