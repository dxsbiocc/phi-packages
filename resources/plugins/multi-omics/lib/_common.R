#!/usr/bin/env Rscript
# Shared helpers for multi-omics R/Bioconductor downstream scripts.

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

info <- function(...) cat(paste0("[mo] ", paste0(..., collapse = ""), "\n"), file = stderr())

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
  "multi-omics"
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

read_matrix_table <- function(path) {
  df <- read_table_auto(path)
  if (ncol(df) < 2L) fail(paste0("Matrix file must have feature column + >=1 sample columns: ", path))
  feats <- make.unique(as.character(df[[1L]]))
  mat <- as.matrix(apply(df[, -1L, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
  rownames(mat) <- feats
  colnames(mat) <- as.character(colnames(df)[-1L])
  mat
}

parse_named_matrices <- function(spec_str) {
  # Accepts comma-separated "name=path,name2=path2"
  items <- split_csv_arg(spec_str)
  if (length(items) < 2L) fail("At least 2 named matrices ('name=path,name2=path2') are required.")
  out <- list()
  for (it in items) {
    pos <- regexpr("=", it, fixed = TRUE)[[1L]]
    if (pos < 2L) fail(paste0("Invalid matrix spec '", it, "'. Expected 'name=path'."))
    nm <- trimws(substr(it, 1L, pos - 1L))
    pth <- trimws(substr(it, pos + 1L, nchar(it)))
    out[[nm]] <- pth
  }
  out
}

infer_matrix_scale <- function(mat) {
  vals <- mat[is.finite(mat)]
  if (length(vals) == 0L) return("empty")
  vmin <- min(vals)
  vmax <- max(vals)
  frac_int <- mean(abs(vals - round(vals)) < 1e-6)
  col_sums <- colSums(pmax(mat, 0), na.rm = TRUE)
  if (vmin >= 0 && vmax <= 1.0001 && median(col_sums, na.rm = TRUE) >= 0.95 && median(col_sums, na.rm = TRUE) <= 1.05) {
    return("relative_compositional")
  }
  if (vmin >= 0 && vmax > 50 && frac_int > 0.95) {
    return("raw_counts")
  }
  if (vmin >= 0 && vmax <= 1.0001) {
    return("proportion_or_beta")
  }
  if (vmin < 0 && vmax < 25) {
    return("zscore_or_log_centered")
  }
  if (vmax <= 35) {
    return("log_normalized")
  }
  "linear_abundance"
}

transform_matrix <- function(mat, method = "none", pseudocount = NULL) {
  m <- tolower(trimws(as.character(method)))
  if (m %in% c("none", "")) return(mat)
  if (m == "log2p1") {
    return(log2(pmax(mat, 0) + 1))
  }
  if (m == "clr") {
    pos <- mat[is.finite(mat) & mat > 0]
    pc <- if (!is.null(pseudocount) && is.finite(pseudocount)) pseudocount else {
      if (length(pos) > 0L) min(pos) * 0.5 else 1e-6
    }
    x <- pmax(mat, 0) + pc
    lx <- log(x)
    # Column-wise geometric mean (samples are columns)
    gm <- colMeans(lx, na.rm = TRUE)
    return(sweep(lx, 2L, gm, FUN = "-"))
  }
  if (m == "zscore") {
    mu <- rowMeans(mat, na.rm = TRUE)
    sdv <- apply(mat, 1L, sd, na.rm = TRUE)
    sdv[!is.finite(sdv) | sdv == 0] <- 1
    return(sweep(sweep(mat, 1L, mu, "-"), 1L, sdv, "/"))
  }
  fail(paste0("Unknown transform method '", method, "'. Use none|log2p1|clr|zscore."))
}

impute_row_median <- function(mat) {
  if (!anyNA(mat)) return(mat)
  for (i in seq_len(nrow(mat))) {
    na_idx <- !is.finite(mat[i, ])
    if (any(na_idx)) {
      med <- median(mat[i, !na_idx], na.rm = TRUE)
      mat[i, na_idx] <- if (is.finite(med)) med else 0
    }
  }
  mat
}

top_var_features <- function(mat, max_features = 2000L) {
  if (is.null(max_features) || is.na(max_features) || nrow(mat) <= max_features) return(mat)
  v <- apply(mat, 1L, var, na.rm = TRUE)
  v[!is.finite(v)] <- -1
  keep <- order(v, decreasing = TRUE)[seq_len(as.integer(max_features))]
  mat[keep, , drop = FALSE]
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

# Publication-grade unified theme (ggprism + ragg)
PHI_PALETTE <- c(
  "#1B4F72", "#C0392B", "#1E8449", "#D4AC0D",
  "#7D3C98", "#16A085", "#E67E22", "#5D6D7E",
  "#2E86C1", "#A93226"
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
  path
}
