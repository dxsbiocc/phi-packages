#!/usr/bin/env Rscript
# Shared helpers for clinical biostatistics R scripts.
# Uses optparse for CLI parsing and phikit.R for JSON envelope + artifact provenance.

suppressPackageStartupMessages({
  library(jsonlite)
  if (!identical(Sys.getenv("PHI_R_NO_DATATABLE"), "1") && requireNamespace("data.table", quietly = TRUE)) {
    library(data.table)
  }
})

# --- Path & phikit bootstrap ------------------------------------------------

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
if (!is.null(.phikit_path)) {
  source(.phikit_path, local = FALSE)
}

info <- function(...) {
  cat(paste0("[clin] ", paste0(..., collapse = ""), "\n"), file = stderr())
}

emit <- function(obj, exit_code = 0L) {
  if (exists("phikit_emit", mode = "function")) {
    phikit_emit(obj, exit_code = exit_code)
  } else {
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
  "clinical"
}

write_artifact <- function(path, tool, title, skill = .infer_skill_name(),
                           inputs = character(0), parameters = NULL,
                           shape = NULL, scientific_context = NULL) {
  inputs <- inputs[!is.na(inputs) & nzchar(inputs)]
  if (exists("phikit_write_artifact", mode = "function")) {
    return(phikit_write_artifact(
      path = path, tool = tool, title = title, skill = skill,
      inputs = inputs, parameters = parameters,
      shape = shape, scientific_context = scientific_context
    ))
  }
  as.character(path)
}

# --- CLI argument parsing (optparse) ----------------------------------------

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
  # Support both --flag value and bare --flag for boolean options
  bool_flags <- vapply(
    Filter(function(s) identical(s$type, "logical"), option_specs),
    function(s) s$flag, character(1L)
  )
  expanded <- character(0)
  i <- 1L
  while (i <= length(raw_args)) {
    tok <- raw_args[[i]]
    if (tok %in% bool_flags) {
      if (i == length(raw_args) || startsWith(raw_args[[i + 1L]], "-")) {
        expanded <- c(expanded, tok, "true")
        i <- i + 1L
        next
      }
    }
    expanded <- c(expanded, tok)
    i <- i + 1L
  }

  if (requireNamespace("optparse", quietly = TRUE)) {
    opt_list <- lapply(option_specs, function(sp) {
      tp <- if (!is.null(sp$type)) sp$type else "character"
      is_bool_opt <- identical(tp, "logical")
      is_multi <- isTRUE(sp$multi)
      if (is_bool_opt) {
        optparse::make_option(
          opt_str = sp$flag, dest = sp$dest, type = "character",
          default = if (!is.null(sp$default)) as.character(sp$default) else "false",
          help = if (!is.null(sp$help)) sp$help else ""
        )
      } else if (is_multi) {
        optparse::make_option(
          opt_str = sp$flag, dest = sp$dest, type = "character",
          action = "append", default = NULL,
          help = if (!is.null(sp$help)) sp$help else ""
        )
      } else {
        optparse::make_option(
          opt_str = sp$flag, dest = sp$dest, type = tp,
          default = sp$default,
          help = if (!is.null(sp$help)) sp$help else ""
        )
      }
    })
    parser <- optparse::OptionParser(option_list = opt_list, description = description)
    opts <- optparse::parse_args(parser, args = expanded)
  } else {
    opts <- .parse_cli_base(option_specs, expanded)
  }

  for (sp in option_specs) {
    val <- opts[[sp$dest]]
    if (identical(sp$type, "logical")) {
      opts[[sp$dest]] <- as_bool(val, default = isTRUE(sp$default))
    } else if (isTRUE(sp$multi)) {
      if (is.null(val)) {
        opts[[sp$dest]] <- character(0)
      } else {
        opts[[sp$dest]] <- unique(unlist(lapply(val, split_csv_arg), use.names = FALSE))
      }
    }
    if (isTRUE(sp$required)) {
      v <- opts[[sp$dest]]
      missing_v <- is.null(v) || length(v) == 0L || (is.character(v) && !nzchar(v[[1L]]))
      if (missing_v) fail(paste0("Missing required option: ", sp$flag))
    }
  }
  opts
}

# --- Table I/O & clinical helpers -------------------------------------------

read_clinical_table <- function(path) {
  if (!file.exists(path)) fail(paste0("Input clinical file not found: ", path))
  na_vals <- c("", "NA", "NaN", "NULL", "null", ".")
  df <- tryCatch({
    if (!identical(Sys.getenv("PHI_R_NO_DATATABLE"), "1") && requireNamespace("data.table", quietly = TRUE)) {
      as.data.frame(data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = na_vals))
    } else {
      first_line <- readLines(path, n = 1L, warn = FALSE)
      sep <- if (length(first_line) > 0L && grepl("\t", first_line, fixed = TRUE)) "\t" else ","
      utils::read.table(path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE,
                        quote = "\"", comment.char = "", na.strings = na_vals)
    }
  }, error = function(e) fail(paste0("Failed to read table '", path, "': ", conditionMessage(e))))
  if (nrow(df) == 0L || ncol(df) == 0L) fail(paste0("Input table is empty: ", path))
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

require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    fail(paste0("Required R package '", pkg, "' is not installed in the active clinical environment."))
  }
}

# Normalize survival event indicator to 0/1/NA
normalize_event <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    out <- ifelse(is.na(x), NA_integer_, ifelse(x > 0, 1L, 0L))
    return(as.integer(out))
  }
  s <- tolower(trimws(as.character(x)))
  out <- rep(NA_integer_, length(s))
  pos <- s %in% c("1", "1:deceased", "dead", "deceased", "death", "event", "yes", "true", "progressed", "recurred", "relapse", "case")
  neg <- s %in% c("0", "0:living", "alive", "living", "censored", "no", "false", "diseasefree", "control")
  out[pos] <- 1L
  out[neg] <- 0L
  num_try <- suppressWarnings(as.numeric(s))
  rem <- is.na(out) & !is.na(num_try)
  out[rem] <- ifelse(num_try[rem] > 0, 1L, 0L)
  out
}

# Normalize binary outcome or treatment to 0/1/NA
normalize_binary <- function(x, positive_label = NULL) {
  if (!is.null(positive_label) && nzchar(positive_label)) {
    s <- trimws(as.character(x))
    out <- ifelse(is.na(s) | !nzchar(s), NA_integer_, ifelse(s == trimws(positive_label), 1L, 0L))
    return(list(y = as.integer(out), positive = trimws(positive_label), negative = "Other"))
  }
  vals <- unique(x[!is.na(x) & nzchar(trimws(as.character(x)))])
  if (length(vals) != 2L) {
    fail(paste0("Expected binary column with 2 unique non-missing levels, found ", length(vals), ": ", paste(head(vals, 5L), collapse = ", ")))
  }
  num_vals <- suppressWarnings(as.numeric(as.character(vals)))
  if (all(!is.na(num_vals)) && setequal(num_vals, c(0, 1))) {
    y <- suppressWarnings(as.integer(as.numeric(as.character(x))))
    return(list(y = y, positive = "1", negative = "0"))
  }
  s <- tolower(trimws(as.character(x)))
  pos_tokens <- c("1", "yes", "true", "case", "treated", "exposed", "positive", "pos", "dead", "event", "high", "malignant", "tumor")
  s_vals <- unique(s[!is.na(s) & nzchar(s)])
  pos_hit <- s_vals[s_vals %in% pos_tokens]
  if (length(pos_hit) == 1L) {
    y <- ifelse(is.na(s) | !nzchar(s), NA_integer_, ifelse(s == pos_hit, 1L, 0L))
    neg_hit <- setdiff(s_vals, pos_hit)[[1L]]
    return(list(y = as.integer(y), positive = pos_hit, negative = neg_hit))
  }
  lvls <- sort(unique(trimws(as.character(vals))))
  y <- ifelse(is.na(x) | !nzchar(trimws(as.character(x))), NA_integer_, ifelse(trimws(as.character(x)) == lvls[[2L]], 1L, 0L))
  list(y = as.integer(y), positive = lvls[[2L]], negative = lvls[[1L]])
}

# Join molecular features from a feature x sample matrix onto clinical table
join_molecular_features <- function(clin_df, matrix_path, features, sample_col = NULL) {
  if (is.null(matrix_path) || !nzchar(matrix_path)) return(clin_df)
  needed <- setdiff(features, colnames(clin_df))
  if (length(needed) == 0L) return(clin_df)
  if (!file.exists(matrix_path)) fail(paste0("Molecular matrix file not found: ", matrix_path))
  mat_df <- read_clinical_table(matrix_path)
  feat_ids <- as.character(mat_df[[1L]])
  mat_vals <- mat_df[, -1L, drop = FALSE]
  rownames(mat_vals) <- make.unique(feat_ids)
  scol <- if (!is.null(sample_col) && nzchar(sample_col)) sample_col else colnames(clin_df)[[1L]]
  if (!(scol %in% colnames(clin_df))) fail(paste0("sample_col '", scol, "' not found in clinical table."))
  sids <- as.character(clin_df[[scol]])
  matched_samples <- intersect(sids, colnames(mat_vals))
  if (length(matched_samples) == 0L) fail("No overlapping sample IDs between clinical table and molecular matrix.")
  for (ft in needed) {
    idx <- which(feat_ids == ft)
    if (length(idx) == 0L) fail(paste0("Feature '", ft, "' not found in clinical table or molecular matrix."))
    row_vec <- suppressWarnings(as.numeric(mat_vals[idx[[1L]], , drop = TRUE]))
    names(row_vec) <- colnames(mat_vals)
    clin_df[[ft]] <- unname(row_vec[sids])
  }
  clin_df
}

infer_time_unit <- function(times) {
  med <- stats::median(times[is.finite(times) & times > 0], na.rm = TRUE)
  if (!is.finite(med)) return("unknown")
  if (med > 180) return("days")
  if (med > 12) return("months")
  "years"
}

# --- Unified publication-grade plotting (aligned with visualization plugin) -

if (!interactive() && identical(grDevices::dev.cur(), 1L)) {
  grDevices::pdf(nullfile())
}

PHI_PALETTE_PRISM <- c(
  "#1d6996", "#cc503e", "#0f8554", "#5f4690", "#e17c05",
  "#38a6a5", "#73af48", "#edad08", "#94346e", "#6f4070"
)

PHI_PALETTE_SAFE <- c(
  "#88ccee", "#cc6677", "#ddcc77", "#117733", "#332288", "#aa4499",
  "#44aa99", "#999933", "#882255", "#661100", "#6699cc", "#888888"
)

phi_palette <- function(n, name = "Prism") {
  n <- max(1L, as.integer(n))
  pool <- if (identical(name, "Safe")) PHI_PALETTE_SAFE else PHI_PALETTE_PRISM
  full <- unique(c(pool, PHI_PALETTE_PRISM, PHI_PALETTE_SAFE))
  if (n <= length(full)) full[seq_len(n)] else grDevices::colorRampPalette(full)(n)
}

theme_phi <- function(base_size = 11, border = TRUE) {
  if (requireNamespace("ggprism", quietly = TRUE)) {
    ggprism::theme_prism(base_size = base_size, border = border) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = base_size - 1, hjust = 0.5, colour = "#475569"),
        legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
        legend.text = ggplot2::element_text(size = base_size - 1.5),
        legend.position = "right"
      )
  } else {
    ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        panel.border = if (border) ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.8) else ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = base_size - 1, hjust = 0.5, colour = "#475569"),
        axis.title = ggplot2::element_text(face = "bold"),
        legend.position = "right"
      )
  }
}

save_ggplot <- function(plot_obj, path, width = 7.5, height = 5.4, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, bg = "white")
  }
}

open_png_device <- function(path, width = 7.5, height = 5.8, res = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = path, width = width, height = height, units = "in", res = res, background = "white")
  } else {
    grDevices::png(filename = path, width = width, height = height, units = "in", res = res, bg = "white")
  }
}
