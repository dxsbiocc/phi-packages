#!/usr/bin/env Rscript
# Shared helpers for metagenomics R/Bioconductor downstream scripts.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(file_arg) == 0L) return(getwd())
  normalizePath(dirname(file_arg[[1L]]), winslash = "/", mustWork = FALSE)
}

.find_phikit <- function() {
  cur <- script_dir()
  for (i in seq_len(8L)) {
    cand <- file.path(cur, "resources", "lib", "phikit", "r", "phikit.R")
    if (file.exists(cand)) return(cand)
    cand2 <- file.path(cur, "lib", "phikit", "r", "phikit.R")
    if (file.exists(cand2)) return(cand2)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}
.phikit_path <- .find_phikit()
if (!is.null(.phikit_path)) source(.phikit_path, local = FALSE)

info <- function(...) cat(paste0("[mg] ", paste0(..., collapse = ""), "\n"), file = stderr())

emit <- function(obj, exit_code = 0L) {
  if (exists("phikit_emit", mode = "function")) phikit_emit(obj, exit_code = exit_code)
  else {
    cat(paste0(jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", na = "null", digits = NA), "\n"))
    quit(save = "no", status = as.integer(exit_code))
  }
}

fail <- function(msg, code = NULL, fix = NULL, details = NULL, exit_code = 1L) {
  info("ERROR: ", msg)
  if (exists("phikit_fail", mode = "function")) {
    phikit_fail(msg, code = code, fix = fix, details = details, exit_code = exit_code)
  } else {
    emit(list(error = as.character(msg)), exit_code = exit_code)
  }
}

.infer_skill_name <- function() {
  sd <- script_dir()
  if (basename(sd) == "scripts") return(basename(dirname(sd)))
  "metagenomics"
}

write_artifact <- function(path, tool, title, skill = .infer_skill_name(),
                           inputs = character(0), parameters = NULL,
                           shape = NULL, scientific_context = NULL) {
  inputs <- inputs[!is.na(inputs) & nzchar(inputs)]
  if (exists("phikit_write_artifact", mode = "function")) {
    return(phikit_write_artifact(path = path, tool = tool, title = title, skill = skill,
                                 inputs = inputs, parameters = parameters,
                                 shape = shape, scientific_context = scientific_context))
  }
  as.character(path)
}

require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    fail(paste0("Required R/Bioconductor package '", pkg, "' is not installed."))
  }
}

as_bool <- function(val, default = FALSE) {
  if (is.null(val) || length(val) == 0L || is.na(val)) return(default)
  if (is.logical(val)) return(isTRUE(val))
  s <- tolower(trimws(as.character(val[[1L]])))
  if (s %in% c("true", "1", "yes", "y", "t")) return(TRUE)
  if (s %in% c("false", "0", "no", "n", "f")) return(FALSE)
  default
}

split_csv_arg <- function(val) {
  if (is.null(val) || length(val) == 0L || is.na(val)) return(character(0))
  out <- unlist(strsplit(as.character(val), ",", fixed = TRUE), use.names = FALSE)
  out <- trimws(out)
  out[nzchar(out)]
}

parse_cli <- function(option_specs, description = "") {
  require_pkg("optparse")
  raw_args <- commandArgs(trailingOnly = TRUE)
  opt_list <- lapply(option_specs, function(sp) {
    tp <- if (!is.null(sp$type)) sp$type else "character"
    if (identical(tp, "logical")) {
      optparse::make_option(
        sp$flag, dest = sp$dest, type = "character",
        default = if (!is.null(sp$default)) as.character(sp$default) else "false",
        help = if (!is.null(sp$help)) sp$help else ""
      )
    } else {
      optparse::make_option(
        sp$flag, dest = sp$dest, type = tp,
        default = sp$default,
        help = if (!is.null(sp$help)) sp$help else ""
      )
    }
  })
  parser <- optparse::OptionParser(option_list = opt_list, description = description)
  parsed <- optparse::parse_args(parser, args = raw_args)
  for (sp in option_specs) {
    if (identical(sp$type, "logical")) {
      parsed[[sp$dest]] <- as_bool(parsed[[sp$dest]], default = isTRUE(sp$default))
    }
  }
  parsed
}

read_table_auto <- function(path) {
  if (!file.exists(path)) fail(paste0("Input file not found: ", path))
  sep <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
  as.data.frame(data.table::fread(path, sep = sep, data.table = FALSE, check.names = FALSE),
                stringsAsFactors = FALSE)
}

TAXPASTA_META_COLS <- c("taxonomy_id", "name", "rank", "lineage", "id_lineage", "rank_lineage")

is_taxpasta_header_file <- function(path) {
  if (!file.exists(path) || dir.exists(path)) return(FALSE)
  lines <- tryCatch(readLines(path, n = 10L, warn = FALSE), error = function(e) character(0))
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) return(FALSE)
  toks <- tolower(trimws(strsplit(lines[[1L]], "[\t,]")[[1L]]))
  length(toks) >= 2L && identical(toks[[1L]], "taxonomy_id")
}

normalize_profiler_sample_ids <- function(raw_names, context_path = NULL) {
  cleaned <- sub(
    "(\\.(kreport|kraken2|krakenuniq|bracken|report_bracken|metaphlan|mpa|centrifuge|kaiju|diamond|ganon|kmcp|motus|sylph|melon|metacache|malt|profile|report|tsv|txt|csv|gz))+$",
    "",
    as.character(raw_names),
    ignore.case = TRUE
  )
  if (!is.null(context_path) && length(cleaned) > 0L && all(nzchar(cleaned))) {
    norm_ctx <- normalizePath(context_path[[1L]], winslash = "/", mustWork = FALSE)
    cand_dbs <- character(0)
    if (dir.exists(norm_ctx)) {
      cand_dbs <- c(cand_dbs, basename(norm_ctx))
    } else {
      stem <- sub("\\.(tsv|csv|txt)(\\.gz)?$", "", basename(norm_ctx), ignore.case = TRUE)
      m <- regexec("^(kraken2|krakenuniq|bracken|metaphlan|centrifuge|kaiju|diamond|ganon|kmcp|motus|sylph|melon|metacache|malt)_(.+?)(-bracken)?$",
                   stem, ignore.case = TRUE)
      reg_m <- regmatches(stem, m)[[1L]]
      if (length(reg_m) >= 3L && nzchar(reg_m[[3L]])) {
        cand_dbs <- c(cand_dbs, reg_m[[3L]])
      }
      cand_dbs <- c(cand_dbs, basename(dirname(norm_ctx)))
    }
    cand_dbs <- unique(cand_dbs[nzchar(cand_dbs) & !tolower(cand_dbs) %in% c(".", "taxpasta", "kraken2", "bracken", "metaphlan", "results")])
    for (db_nm in cand_dbs) {
      suf <- paste0("_", db_nm)
      has_suf <- endsWith(tolower(cleaned), tolower(suf))
      if (all(has_suf)) {
        stripped <- substr(cleaned, 1L, nchar(cleaned) - nchar(suf))
        if (all(nzchar(stripped)) && length(unique(stripped)) == length(unique(cleaned))) {
          cleaned <- stripped
          break
        }
      }
    }
  }
  cleaned
}

read_abundance_matrix <- function(path) {
  df <- read_table_auto(path)
  if (ncol(df) < 2L) fail(paste0("Abundance table must have taxon column + >=1 sample columns: ", path))
  cnames_lc <- tolower(trimws(colnames(df)))

  if (identical(cnames_lc[[1L]], "taxonomy_id")) {
    meta_mask <- cnames_lc %in% TAXPASTA_META_COLS
    first_sample_idx <- which(!meta_mask)
    if (length(first_sample_idx) == 0L) {
      fail(paste0("TaxPasta table contains no sample abundance columns: ", path))
    }
    tax_ids_raw <- trimws(as.character(df[[1L]]))
    non_unclass <- !tax_ids_raw %in% c("0", "-1", "")
    if (any(non_unclass) && !all(non_unclass)) {
      df <- df[non_unclass, , drop = FALSE]
    }
    sample_cols <- seq.int(first_sample_idx[[1L]], ncol(df))
    tax_ids <- trimws(as.character(df[[1L]]))
    name_idx <- match("name", cnames_lc[seq_len(first_sample_idx[[1L]] - 1L)])
    rank_idx <- match("rank", cnames_lc[seq_len(first_sample_idx[[1L]] - 1L)])
    if (!is.na(rank_idx)) {
      ranks <- unique(tolower(trimws(as.character(df[[rank_idx]]))))
      ranks <- ranks[nzchar(ranks) & !ranks %in% c("no rank", "unclassified", "root")]
      if (length(ranks) > 1L) {
        info("WARNING: TaxPasta table contains multiple taxonomic ranks (",
             paste(head(ranks, 6L), collapse = ", "),
             "); consider filtering/rolling up to a single rank via mg_merge.R --format taxpasta --rank S first.")
      }
    }
    if (!is.na(name_idx)) {
      nm <- trimws(as.character(df[[name_idx]]))
      raw_labels <- ifelse(nzchar(nm) & !is.na(nm), nm, tax_ids)
    } else {
      raw_labels <- tax_ids
    }
    taxa <- make.unique(raw_labels)
    sub_df <- df[, sample_cols, drop = FALSE]
    mat <- vapply(sub_df, function(x) suppressWarnings(as.numeric(x)), numeric(nrow(sub_df)))
    if (is.null(dim(mat))) {
      mat <- matrix(mat, nrow = nrow(sub_df), ncol = ncol(sub_df))
    }
    mat[!is.finite(mat)] <- 0
    rownames(mat) <- taxa
    colnames(mat) <- make.unique(normalize_profiler_sample_ids(colnames(sub_df), context_path = path))
    return(mat)
  }

  taxa <- make.unique(as.character(df[[1L]]))
  sub_df <- df[, -1L, drop = FALSE]
  mat <- vapply(sub_df, function(x) suppressWarnings(as.numeric(x)), numeric(nrow(sub_df)))
  if (is.null(dim(mat))) {
    mat <- matrix(mat, nrow = nrow(sub_df), ncol = ncol(sub_df))
  }
  mat[!is.finite(mat)] <- 0
  rownames(mat) <- taxa
  colnames(mat) <- as.character(colnames(sub_df))
  mat
}

load_metadata <- function(path, sample_col = "sample") {
  if (is.null(path) || !nzchar(path)) return(NULL)
  df <- read_table_auto(path)
  scol <- if (sample_col %in% colnames(df)) sample_col else colnames(df)[[1L]]
  df[[scol]] <- as.character(df[[scol]])
  rownames(df) <- make.unique(df[[scol]])
  attr(df, "sample_col") <- scol
  df
}

infer_value_kind <- function(mat) {
  vals <- mat[is.finite(mat)]
  if (length(vals) == 0L) return("empty")
  frac_int <- mean(abs(vals - round(vals)) < 1e-6)
  cs <- colSums(pmax(mat, 0), na.rm = TRUE)
  if (frac_int > 0.98 && max(vals) > 10 && median(cs) > 100) return("counts")
  if (max(vals) <= 1.0001 && median(cs) >= 0.9 && median(cs) <= 1.1) return("relative")
  if (max(vals) <= 100.01 && median(cs) >= 90 && median(cs) <= 110) return("percentage")
  "continuous"
}

to_relative <- function(mat) {
  cs <- colSums(pmax(mat, 0), na.rm = TRUE)
  cs[cs == 0] <- 1
  sweep(pmax(mat, 0), 2L, cs, FUN = "/")
}

clr_transform <- function(mat, pseudocount = NULL) {
  pos <- mat[is.finite(mat) & mat > 0]
  pc <- if (!is.null(pseudocount) && is.finite(pseudocount)) pseudocount else {
    if (length(pos) > 0L) min(pos) * 0.5 else 1e-6
  }
  lx <- log(pmax(mat, 0) + pc)
  sweep(lx, 2L, colMeans(lx, na.rm = TRUE), FUN = "-")
}

PHI_PALETTE <- c(
  "#1B4F72", "#C0392B", "#1E8449", "#D4AC0D",
  "#7D3C98", "#16A085", "#E67E22", "#5D6D7E",
  "#2E86C1", "#A93226", "#27AE60", "#8E44AD"
)

theme_phi <- function(base_size = 11) {
  require_pkg("ggplot2")
  if (requireNamespace("ggprism", quietly = TRUE)) {
    ggprism::theme_prism(base_size = base_size) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0, size = base_size + 1),
        plot.subtitle = ggplot2::element_text(color = "#4A5568", hjust = 0, size = base_size - 1),
        legend.title = ggplot2::element_text(face = "bold"),
        strip.text = ggplot2::element_text(face = "bold")
      )
  } else {
    ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0),
        plot.subtitle = ggplot2::element_text(color = "#4A5568", hjust = 0)
      )
  }
}

save_png <- function(plot_obj, path, width = 8, height = 6, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, bg = "white")
  }
  invisible(path)
}
