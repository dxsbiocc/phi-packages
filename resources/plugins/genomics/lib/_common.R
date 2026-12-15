#!/usr/bin/env Rscript
# Shared helpers for cancer genomics R/Bioconductor scripts.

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

info <- function(...) cat(paste0("[gen] ", paste0(..., collapse = ""), "\n"), file = stderr())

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
  "genomics"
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

parse_cli <- function(option_specs, description = "") {
  require_pkg("optparse")
  raw_args <- commandArgs(trailingOnly = TRUE)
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
  bool_flags <- vapply(Filter(function(s) identical(s$type, "logical"), option_specs), function(s) s$flag, character(1L))
  expanded <- character(0); i <- 1L
  while (i <= length(raw_args)) {
    tok <- raw_args[[i]]
    if (tok %in% bool_flags && (i == length(raw_args) || startsWith(raw_args[[i + 1L]], "-"))) {
      expanded <- c(expanded, tok, "true"); i <- i + 1L; next
    }
    expanded <- c(expanded, tok); i <- i + 1L
  }
  opts <- optparse::parse_args(optparse::OptionParser(option_list = opt_list, description = description), args = expanded)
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
  df <- as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = c("", "NA", "NaN", "NULL", ".")))
  colnames(df) <- trimws(colnames(df))
  df
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(as.data.frame(df), file = path, sep = "\t", na = "NA", quote = FALSE)
  invisible(path)
}

NONSYN_CLASSES <- c(
  "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
  "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"
)

detect_vaf_vector <- function(df, vaf_col = NULL) {
  cols <- colnames(df)
  if (!is.null(vaf_col) && vaf_col %in% cols) {
    v <- suppressWarnings(as.numeric(df[[vaf_col]]))
    if (max(v, na.rm = TRUE) > 1.5) v <- v / 100
    return(v)
  }
  cand <- intersect(c("t_vaf", "VAF", "i_TumorVAF_WU", "Tumor_VAF", "AF"), cols)
  if (length(cand) > 0L) {
    v <- suppressWarnings(as.numeric(df[[cand[[1L]]]]))
    if (max(v, na.rm = TRUE) > 1.5) v <- v / 100
    return(v)
  }
  if (all(c("t_alt_count", "t_depth") %in% cols)) {
    alt <- suppressWarnings(as.numeric(df$t_alt_count))
    dep <- suppressWarnings(as.numeric(df$t_depth))
    return(ifelse(is.finite(dep) & dep > 0, alt / dep, NA_real_))
  }
  if (all(c("t_alt_count", "t_ref_count") %in% cols)) {
    alt <- suppressWarnings(as.numeric(df$t_alt_count))
    ref <- suppressWarnings(as.numeric(df$t_ref_count))
    return(ifelse(is.finite(alt + ref) & (alt + ref) > 0, alt / (alt + ref), NA_real_))
  }
  rep(NA_real_, nrow(df))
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

save_ggplot <- function(plot_obj, path, width = 8.0, height = 5.4, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggplot2::ggsave(path, plot = plot_obj, width = width, height = height, dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
  }
}

open_png_device <- function(path, width = 9.0, height = 6.5, res = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(path, width = width, height = height, units = "in", res = res, background = "white")
  else grDevices::png(path, width = width, height = height, units = "in", res = res, bg = "white")
}
