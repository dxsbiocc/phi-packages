#!/usr/bin/env Rscript
# Shared helpers for methylation R/Bioconductor scripts.

suppressPackageStartupMessages({
  library(jsonlite)
  if (!identical(Sys.getenv("PHI_R_NO_DATATABLE"), "1") && requireNamespace("data.table", quietly = TRUE)) {
    library(data.table)
  }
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

info <- function(...) cat(paste0("[meth] ", paste0(..., collapse = ""), "\n"), file = stderr())

emit <- function(obj, exit_code = 0L) {
  if (exists("phikit_emit", mode = "function")) phikit_emit(obj, exit_code = exit_code)
  else { cat(paste0(jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", na = "null", digits = NA), "\n")); quit(save = "no", status = as.integer(exit_code)) }
}

fail <- function(msg, code = NULL, fix = NULL, details = NULL, exit_code = 1L) {
  info("ERROR: ", msg)
  if (exists("phikit_fail", mode = "function")) phikit_fail(msg, code = code, fix = fix, details = details, exit_code = exit_code)
  else emit(list(error = as.character(msg)), exit_code = exit_code)
}

.infer_skill_name <- function() {
  sd <- script_dir()
  if (basename(sd) == "scripts") return(basename(dirname(sd)))
  "methylation"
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
  if (!requireNamespace(pkg, quietly = TRUE)) fail(paste0("Required R/Bioconductor package '", pkg, "' is not installed."))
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
  if (is.null(val) || length(val) == 0L) return(character(0))
  out <- unlist(strsplit(as.character(val), ",", fixed = TRUE), use.names = FALSE)
  out <- trimws(out)
  out[nzchar(out)]
}

.parse_cli_base <- function(option_specs, expanded) {
  opts <- list()
  flag_map <- list()
  for (sp in option_specs) {
    tp <- if (!is.null(sp$type)) sp$type else "character"
    opts[[sp$dest]] <- if (identical(tp, "logical")) {
      if (!is.null(sp$default)) as.character(sp$default) else "false"
    } else if (isTRUE(sp$multi)) {
      NULL
    } else {
      sp$default
    }
    flag_map[[sp$flag]] <- sp
  }
  i <- 1L
  while (i <= length(expanded)) {
    tok <- expanded[[i]]
    if (grepl("^--[^=]+=", tok)) {
      parts <- strsplit(tok, "=", fixed = TRUE)[[1L]]
      flg <- parts[[1L]]
      val <- paste(parts[-1L], collapse = "=")
      sp <- flag_map[[flg]]
      if (is.null(sp)) fail(paste0("Unknown option: ", flg))
    } else if (tok %in% names(flag_map)) {
      sp <- flag_map[[tok]]
      if (i == length(expanded)) fail(paste0("Option requires a value: ", tok))
      val <- expanded[[i + 1L]]
      i <- i + 1L
    } else if (startsWith(tok, "-")) {
      fail(paste0("Unknown option: ", tok))
    } else {
      i <- i + 1L
      next
    }
    tp <- if (!is.null(sp$type)) sp$type else "character"
    if (isTRUE(sp$multi)) {
      opts[[sp$dest]] <- c(opts[[sp$dest]], val)
    } else if (identical(tp, "integer")) {
      opts[[sp$dest]] <- suppressWarnings(as.integer(val))
    } else if (identical(tp, "double")) {
      opts[[sp$dest]] <- suppressWarnings(as.numeric(val))
    } else {
      opts[[sp$dest]] <- val
    }
    i <- i + 1L
  }
  opts
}

parse_cli <- function(option_specs, description = "") {
  raw_args <- commandArgs(trailingOnly = TRUE)
  bool_flags <- vapply(Filter(function(s) identical(s$type, "logical"), option_specs), function(s) s$flag, character(1L))
  expanded <- character(0); i <- 1L
  while (i <= length(raw_args)) {
    tok <- raw_args[[i]]
    if (tok %in% bool_flags && (i == length(raw_args) || startsWith(raw_args[[i + 1L]], "-"))) {
      expanded <- c(expanded, tok, "true"); i <- i + 1L; next
    }
    expanded <- c(expanded, tok); i <- i + 1L
  }
  if (requireNamespace("optparse", quietly = TRUE)) {
    opt_list <- lapply(option_specs, function(sp) {
      tp <- if (!is.null(sp$type)) sp$type else "character"
      if (identical(tp, "logical")) {
        optparse::make_option(sp$flag, dest = sp$dest, type = "character",
                              default = if (!is.null(sp$default)) as.character(sp$default) else "false",
                              help = if (!is.null(sp$help)) sp$help else "")
      } else if (isTRUE(sp$multi)) {
        optparse::make_option(sp$flag, dest = sp$dest, type = "character", action = "append", default = NULL,
                              help = if (!is.null(sp$help)) sp$help else "")
      } else {
        optparse::make_option(sp$flag, dest = sp$dest, type = tp, default = sp$default,
                              help = if (!is.null(sp$help)) sp$help else "")
      }
    })
    opts <- optparse::parse_args(optparse::OptionParser(option_list = opt_list, description = description), args = expanded)
  } else {
    opts <- .parse_cli_base(option_specs, expanded)
  }
  for (sp in option_specs) {
    val <- opts[[sp$dest]]
    if (identical(sp$type, "logical")) opts[[sp$dest]] <- as_bool(val, isTRUE(sp$default))
    else if (isTRUE(sp$multi)) opts[[sp$dest]] <- if (is.null(val)) character(0) else unique(unlist(lapply(val, split_csv_arg), use.names = FALSE))
    if (isTRUE(sp$required)) {
      v <- opts[[sp$dest]]
      if (is.null(v) || length(v) == 0L || (is.character(v) && !nzchar(v[[1L]]))) fail(paste0("Missing required option: ", sp$flag))
    }
  }
  opts
}

read_table <- function(path) {
  if (!file.exists(path)) fail(paste0("File not found: ", path))
  if (!identical(Sys.getenv("PHI_R_NO_DATATABLE"), "1") && requireNamespace("data.table", quietly = TRUE)) {
    df <- as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = c("", "NA", "NaN", "NULL")))
  } else {
    first_line <- readLines(path, n = 1L, warn = FALSE)
    sep <- if (length(first_line) > 0L && grepl("\t", first_line, fixed = TRUE)) "\t" else ","
    df <- utils::read.table(path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE,
                            quote = "\"", comment.char = "", na.strings = c("", "NA", "NaN", "NULL"))
  }
  colnames(df) <- trimws(colnames(df))
  df
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!identical(Sys.getenv("PHI_R_NO_DATATABLE"), "1") && requireNamespace("data.table", quietly = TRUE)) {
    data.table::fwrite(as.data.frame(df), file = path, sep = "\t", na = "NA", quote = FALSE)
  } else {
    utils::write.table(as.data.frame(df), file = path, sep = "\t", row.names = FALSE, col.names = TRUE, na = "NA", quote = FALSE)
  }
  invisible(path)
}

read_meth_matrix <- function(path) {
  df <- read_table(path)
  if (ncol(df) < 2L) fail("Methylation matrix must have feature ID column + >= 1 sample columns.")
  ids <- as.character(df[[1L]])
  sample_cols <- colnames(df)[-1L]
  num_cols <- lapply(df[, -1L, drop = FALSE], function(x) suppressWarnings(as.numeric(x)))
  mat <- matrix(unlist(num_cols, use.names = FALSE), nrow = nrow(df), ncol = length(sample_cols),
                dimnames = list(make.unique(ids), sample_cols))
  vals <- mat[is.finite(mat)]
  if (length(vals) == 0L) fail("No finite numeric values in methylation matrix.")
  q01 <- stats::quantile(vals, 0.01); q99 <- stats::quantile(vals, 0.99)
  scale <- if (q01 >= -0.05 && q99 <= 1.05) "beta" else if (q01 >= 0 && q99 <= 100.5 && q99 > 1.5) "percent" else "m_value"
  if (scale == "percent") { mat <- mat / 100; scale <- "beta" }
  list(mat = mat, scale = scale)
}

beta_to_m <- function(b, eps = 1e-4) {
  bc <- pmin(pmax(b, eps), 1 - eps)
  log2(bc / (1 - bc))
}

m_to_beta <- function(m) {
  2^m / (2^m + 1)
}

parse_cpg_coords <- function(ids) {
  # Parse chr:pos or chr:start-end
  m <- regexec("^(chr[0-9XYM]+|[0-9XYM]+):([0-9]+)(?:-([0-9]+))?", ids, perl = TRUE)
  hits <- regmatches(ids, m)
  chrom <- vapply(hits, function(h) if (length(h) >= 3L) h[[2L]] else NA_character_, character(1L))
  pos <- vapply(hits, function(h) if (length(h) >= 3L) suppressWarnings(as.integer(h[[3L]])) else NA_integer_, integer(1L))
  data.frame(feature_id = ids, chrom = chrom, pos = pos, stringsAsFactors = FALSE)
}

# --- Unified publication-grade plotting -------------------------------------

if (!interactive() && identical(grDevices::dev.cur(), 1L)) grDevices::pdf(nullfile())

PHI_PALETTE_PRISM <- c("#1d6996", "#cc503e", "#0f8554", "#5f4690", "#e17c05", "#38a6a5", "#73af48", "#edad08", "#94346e")
phi_palette <- function(n) {
  n <- max(1L, as.integer(n))
  if (n <= length(PHI_PALETTE_PRISM)) PHI_PALETTE_PRISM[seq_len(n)] else grDevices::colorRampPalette(PHI_PALETTE_PRISM)(n)
}

theme_phi <- function(base_size = 11, border = TRUE) {
  if (requireNamespace("ggprism", quietly = TRUE)) {
    ggprism::theme_prism(base_size = base_size, border = border) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
                     plot.subtitle = ggplot2::element_text(size = base_size - 1, hjust = 0.5, colour = "#475569"),
                     legend.title = ggplot2::element_text(face = "bold", size = base_size - 1))
  } else {
    ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(panel.border = if (border) ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.8) else ggplot2::element_blank(),
                     plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
                     axis.title = ggplot2::element_text(face = "bold"))
  }
}

save_ggplot <- function(plot_obj, path, width = 7.8, height = 5.4, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggplot2::ggsave(path, plot = plot_obj, width = width, height = height, dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
  }
}
