#!/usr/bin/env Rscript
# Shared helpers for metabolomics R/Bioconductor (RforMassSpectrometry) scripts.
# Uses optparse for CLI parsing and phikit.R for JSON envelope + artifact provenance.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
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
  cat(paste0("[mb] ", paste0(..., collapse = ""), "\n"), file = stderr())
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

bh_fdr <- function(pvals) {
  stats::p.adjust(as.numeric(pvals), method = "BH")
}

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0L) b else a
}

file_sha256 <- function(path) {
  if (exists("phikit_file_sha256", mode = "function")) {
    h <- phikit_file_sha256(path)
    if (!is.null(h)) return(paste0(unclass(as.character(h)), collapse = ""))
  }
  if (requireNamespace("openssl", quietly = TRUE)) {
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
    return(paste0(unclass(as.character(openssl::sha256(con))), collapse = ""))
  }
  NA_character_
}

.infer_skill_name <- function() {
  sd <- script_dir()
  if (basename(sd) == "scripts") {
    return(basename(dirname(sd)))
  }
  "metabolomics"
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

# --- CLI argument parsing (optparse primary) --------------------------------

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

parse_cli_args <- function(option_specs, description = "", raw_args = commandArgs(trailingOnly = TRUE)) {
  spec_by_flag <- list()
  for (sp in option_specs) {
    spec_by_flag[[sp$flag]] <- sp
  }

  multi_values <- list()
  cleaned_args <- character(0)
  i <- 1L
  n <- length(raw_args)
  while (i <= n) {
    tok <- raw_args[[i]]
    if (startsWith(tok, "--") && grepl("=", tok, fixed = TRUE)) {
      eq <- regexpr("=", tok, fixed = TRUE)[[1L]]
      fl <- substr(tok, 1L, eq - 1L)
      vl <- substr(tok, eq + 1L, nchar(tok))
      sp <- spec_by_flag[[fl]]
      if (!is.null(sp) && isTRUE(sp$multiple)) {
        multi_values[[sp$dest]] <- c(multi_values[[sp$dest]], vl)
      } else {
        cleaned_args <- c(cleaned_args, fl, vl)
      }
      i <- i + 1L
      next
    }
    sp <- spec_by_flag[[tok]]
    if (!is.null(sp) && isTRUE(sp$multiple)) {
      i <- i + 1L
      while (i <= n && !startsWith(raw_args[[i]], "--")) {
        multi_values[[sp$dest]] <- c(multi_values[[sp$dest]], raw_args[[i]])
        i <- i + 1L
      }
      next
    }
    if (!is.null(sp) && identical(sp$type, "logical")) {
      if (i < n && tolower(raw_args[[i + 1L]]) %in% c("true", "false", "1", "0", "yes", "no")) {
        cleaned_args <- c(cleaned_args, tok, raw_args[[i + 1L]])
        i <- i + 2L
      } else {
        cleaned_args <- c(cleaned_args, tok, "true")
        i <- i + 1L
      }
      next
    }
    cleaned_args <- c(cleaned_args, tok)
    i <- i + 1L
  }

  parsed <- list()
  if (requireNamespace("optparse", quietly = TRUE)) {
    opt_list <- lapply(option_specs, function(sp) {
      tp <- if (identical(sp$type, "logical") || isTRUE(sp$multiple)) "character" else (sp$type %||% "character")
      def <- if (identical(sp$type, "logical")) {
        if (is.null(sp$default)) NULL else ifelse(isTRUE(sp$default), "true", "false")
      } else if (isTRUE(sp$multiple)) {
        NULL
      } else {
        sp$default
      }
      optparse::make_option(
        opt_str = sp$flag,
        type = tp,
        default = def,
        dest = sp$dest,
        help = sp$help %||% ""
      )
    })
    parser <- optparse::OptionParser(option_list = opt_list, description = description)
    parsed <- tryCatch(
      optparse::parse_args(parser, args = cleaned_args),
      error = function(e) fail(paste("CLI argument error:", conditionMessage(e)))
    )
  } else {
    for (sp in option_specs) {
      parsed[sp$dest] <- list(sp$default)
    }
    j <- 1L
    m <- length(cleaned_args)
    while (j <= m) {
      tok <- cleaned_args[[j]]
      if (tok %in% c("-h", "--help")) {
        cat(description, "\n\nOptions:\n", sep = "")
        for (sp in option_specs) {
          cat(sprintf("  %-24s %s\n", sp$flag, sp$help %||% ""))
        }
        quit(save = "no", status = 0L)
      }
      sp <- spec_by_flag[[tok]]
      if (is.null(sp)) {
        fail(paste("Unknown CLI option:", tok))
      }
      if (j == m) fail(paste("Missing value for option:", tok))
      parsed[[sp$dest]] <- cleaned_args[[j + 1L]]
      j <- j + 2L
    }
  }

  for (sp in option_specs) {
    d <- sp$dest
    if (!(d %in% names(parsed))) {
      parsed[d] <- list(NULL)
    }
    val_d <- parsed[[d]]
    if (isTRUE(sp$multiple)) {
      vals <- multi_values[[d]]
      if (is.null(vals) && !is.null(val_d)) vals <- as.character(val_d)
      parsed[d] <- list(if (is.null(vals)) character(0) else as.character(vals))
    } else if (identical(sp$type, "logical")) {
      parsed[d] <- list(as_bool(val_d, default = isTRUE(sp$default)))
    } else if (identical(sp$type, "integer") && !is.null(val_d)) {
      v <- suppressWarnings(as.integer(val_d))
      if (is.na(v)) fail(sprintf("Option %s expects an integer, got '%s'", sp$flag, as.character(val_d)))
      parsed[d] <- list(v)
    } else if (identical(sp$type, "double") && !is.null(val_d)) {
      v <- suppressWarnings(as.numeric(val_d))
      if (is.na(v)) fail(sprintf("Option %s expects a number, got '%s'", sp$flag, as.character(val_d)))
      parsed[d] <- list(v)
    }
    if (isTRUE(sp$required)) {
      v <- parsed[[d]]
      if (is.null(v) || length(v) == 0L || (is.character(v) && all(!nzchar(v)))) {
        fail(sprintf("Missing required option: %s", sp$flag))
      }
    }
  }
  parsed
}

# --- Table I/O & Metabolomics feature-table parsing -------------------------

read_table_auto <- function(path) {
  if (!file.exists(path)) fail(paste("Input file not found:", path))
  hdr <- tryCatch(
    colnames(data.table::fread(path, nrows = 0L, data.table = FALSE, check.names = FALSE)),
    error = function(e) character(0)
  )
  id_force <- hdr[tolower(trimws(hdr)) %in% c(
    "id", "feature_id", "feature_ids", "consensus_uid",
    "row id", "alignment id", "peak_id", "feature"
  )]
  col_classes <- if (length(id_force) > 0L) list(character = id_force) else NULL
  df <- tryCatch(
    data.table::fread(
      path,
      data.table = FALSE,
      check.names = FALSE,
      colClasses = col_classes,
      na.strings = c("", "NA", "NaN", "null", "NULL", "N/A")
    ),
    error = function(e) fail(paste("Failed to read table", path, ":", conditionMessage(e)))
  )
  if (nrow(df) == 0L || ncol(df) == 0L) fail(paste("Empty table:", path))
  df
}

write_tsv_utf8 <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(df, file = path, sep = "\t", quote = FALSE, na = "NA")
}

.META_COL_PATTERNS <- c(
  "^feature(_?ids?)?$", "^id$", "^row\\s*id$", "^alignment\\s*id$", "^peak(_?id)?$",
  "^name$", "^metabolite(_?name)?$", "^compound(_?name)?$", "^lipid(_?name)?$",
  "^mz$", "^m/z$", "^mzmed$", "^mzmin$", "^mzmax$", "^row\\s*m/z$", "^average\\s*mz$",
  "^precursor\\s*mz$", "^neutral_mass$", "^exact_mass$",
  "^rt$", "^rtmed$", "^rtmin$", "^rtmax$", "^row\\s*retention\\s*time$",
  "^average\\s*rt.*", "^retention_?time.*", "^ri$", "^ccs$",
  "^adduct.*", "^ion_?mode$", "^polarity$", "^charge$", "^quality$", "^formula$",
  "^inchikey$", "^inchi$", "^smiles$", "^ontology$", "^class$", "^subclass$",
  "^lipid_?class$", "^superclass$", "^hmdb.*$", "^kegg.*$", "^chebi.*$", "^pubchem.*$",
  "^isotopes?$", "^pcgroup$", "^pseudospectrum.*$", "^cluster.*$", "^group_?id$",
  "^npeaks$", "^ms/?ms.*$", "^spectrum.*$", "^reference.*$", "^comment.*$",
  "^fill\\s*%$", "^s/n.*$", "^dot\\s*product.*$", "^total\\s*score.*$",
  "^msi_?level$", "^annotation.*$", "^match.*$",
  "^mean_.*$", "^median_.*$", "^log2?fc$", "^log2foldchange$", "^lfc$",
  "^stat$", "^t$", "^f$", "^p_?val(ue)?$", "^p_?adj$", "^fdr$", "^q_?val(ue)?$",
  "^direction$", "^significant$", "^vip(_pred)?$", "^p_cov$", "^p_corr$",
  "^qc_rsd.*$", "^qc_detection$", "^bio_detection$", "^blank_ratio$",
  "^pass_.*$", "^retained$", "^rsd_delta$", "^rescued_.*$"
)

.is_meta_col <- function(col_name) {
  lc <- tolower(trimws(col_name))
  if (!nzchar(lc)) return(TRUE)
  any(vapply(.META_COL_PATTERNS, function(p) grepl(p, lc, perl = TRUE), logical(1)))
}

infer_feature_format <- function(cols) {
  lc <- tolower(trimws(cols))
  if (all(c("rt", "mz", "charge", "quality", "feature_ids") %in% lc)) return("metaboigniter")
  if (any(grepl("^row\\s*m/z$", lc)) || any(grepl("peak\\s*area$", lc))) return("mzmine")
  if (any(grepl("^alignment\\s*id$", lc)) || any(grepl("^average\\s*mz$", lc))) return("msdial")
  if (all(c("mzmed", "rtmed") %in% lc)) return("xcms")
  if (length(cols) >= 2L && lc[[1L]] %in% c("sample", "samples") && !any(lc %in% c("mz", "mzmed", "rt", "rtmed"))) {
    return("metaboanalyst")
  }
  "generic"
}

infer_rt_unit <- function(rt_vec) {
  v <- suppressWarnings(as.numeric(rt_vec))
  v <- v[is.finite(v) & v > 0]
  if (length(v) == 0L) return("unknown")
  if (stats::median(v) > 60) "seconds" else "minutes"
}

read_feature_table <- function(path, allow_no_samples = FALSE) {
  df <- read_table_auto(path)
  cols <- colnames(df)
  lc <- tolower(trimws(cols))
  fmt <- infer_feature_format(cols)

  pick_col <- function(cands) {
    for (c in cands) {
      idx <- which(lc == c)
      if (length(idx) > 0L) return(cols[[idx[[1L]]]])
    }
    NULL
  }

  id_col <- pick_col(c("feature_id", "feature", "id", "row id", "alignment id", "metabolite", "compound", "name", "peak_id", "v1"))
  mz_col <- pick_col(c("mz", "mzmed", "m/z", "row m/z", "average mz", "precursor mz", "average m/z"))
  rt_col <- pick_col(c("rt", "rtmed", "row retention time", "average rt(min)", "average rt", "retention_time", "retention time"))
  name_col <- pick_col(c("metabolite_name", "compound_name", "name", "metabolite", "compound", "lipid_name"))

  # Identify sample intensity columns: non-metadata columns that coerce mostly to numeric
  sample_cols <- character(0)
  meta_cols <- character(0)
  for (j in seq_along(cols)) {
    cn <- cols[[j]]
    if (j == 1L && (is.null(id_col) || identical(cn, id_col))) {
      meta_cols <- c(meta_cols, cn)
      next
    }
    if (.is_meta_col(cn)) {
      meta_cols <- c(meta_cols, cn)
      next
    }
    num <- suppressWarnings(as.numeric(df[[j]]))
    non_na_raw <- sum(!is.na(df[[j]]) & nzchar(trimws(as.character(df[[j]]))))
    non_na_num <- sum(is.finite(num))
    if (non_na_raw == 0L || (non_na_num / max(1L, non_na_raw)) >= 0.80) {
      sample_cols <- c(sample_cols, cn)
    } else {
      meta_cols <- c(meta_cols, cn)
    }
  }

  # Clean MZmine " Peak area" / " Peak height" and OpenMS/mzML path prefixes & suffixes from sample names
  clean_sample_names <- sub("\\s+Peak\\s+(area|height)$", "", sample_cols, ignore.case = TRUE)
  is_ms_file <- grepl("\\.(mzML|mzXML|cdf|raw|featureXML|consensusXML)$", clean_sample_names, ignore.case = TRUE)
  if (any(is_ms_file)) {
    clean_sample_names[is_ms_file] <- basename(clean_sample_names[is_ms_file])
  }
  clean_sample_names <- sub("\\.(mzML|mzXML|cdf|raw|featureXML|consensusXML)$", "", clean_sample_names, ignore.case = TRUE)

  if (length(sample_cols) == 0L) {
    if (!isTRUE(allow_no_samples)) {
      fail(sprintf("No numeric sample intensity columns detected in feature table: %s (columns: %s)",
                   path, paste(cols, collapse = ", ")))
    }
    mat <- NULL
    clean_sample_names <- character(0)
  }

  # Build feature IDs
  if (!is.null(id_col)) {
    fids <- trimws(as.character(df[[id_col]]))
  } else {
    fids <- trimws(as.character(df[[1L]]))
  }
  empty_id <- is.na(fids) | !nzchar(fids)
  if (any(empty_id)) {
    fids[empty_id] <- sprintf("FT%05d", which(empty_id))
  }
  if (any(duplicated(fids))) {
    fids <- make.unique(fids, sep = "_")
  }

  mz_vec <- if (!is.null(mz_col)) suppressWarnings(as.numeric(df[[mz_col]])) else rep(NA_real_, nrow(df))
  rt_vec <- if (!is.null(rt_col)) suppressWarnings(as.numeric(df[[rt_col]])) else rep(NA_real_, nrow(df))
  rt_unit <- infer_rt_unit(rt_vec)

  if (length(sample_cols) > 0L) {
    mat <- do.call(cbind, lapply(sample_cols, function(cn) suppressWarnings(as.numeric(df[[cn]]))))
    if (!is.matrix(mat)) mat <- matrix(mat, nrow = nrow(df))
    rownames(mat) <- fids
    colnames(mat) <- clean_sample_names
  }

  annot_df <- data.frame(
    feature_id = fids,
    mz = mz_vec,
    rt = rt_vec,
    stringsAsFactors = FALSE
  )
  if (!is.null(name_col) && !(name_col %in% c("feature_id", "mz", "rt"))) {
    annot_df$name <- as.character(df[[name_col]])
  }
  # Preserve any extra annotation columns
  extra_meta <- setdiff(meta_cols, c(id_col, mz_col, rt_col, name_col))
  for (em in extra_meta) {
    if (!(em %in% colnames(annot_df))) {
      annot_df[[em]] <- df[[em]]
    }
  }

  list(
    format = fmt,
    feature_ids = fids,
    mz = mz_vec,
    rt = rt_vec,
    rt_unit = rt_unit,
    annot_df = annot_df,
    intensity_mat = mat,
    sample_names = clean_sample_names,
    raw_sample_cols = sample_cols
  )
}

build_feature_output_df <- function(annot_df, mat) {
  idx <- match(rownames(mat), annot_df$feature_id)
  ann <- annot_df[idx, , drop = FALSE]
  # Drop all-NA mz/rt only if both were missing originally, else keep standard columns
  out <- cbind(ann, as.data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE))
  rownames(out) <- NULL
  out
}

read_metadata_table <- function(path, sample_col = NULL) {
  df <- read_table_auto(path)
  scol <- if (!is.null(sample_col) && nzchar(sample_col)) sample_col else colnames(df)[[1L]]
  if (!(scol %in% colnames(df))) {
    fail(sprintf("sample_col '%s' not found in metadata columns: %s", scol, paste(colnames(df), collapse = ", ")))
  }
  df[[scol]] <- trimws(as.character(df[[scol]]))
  list(df = df, sample_col = scol)
}

detect_qc_blank <- function(sample_names, meta_df = NULL, sample_col = NULL,
                            group_col = NULL, qc_label = NULL, blank_label = NULL) {
  snames <- as.character(sample_names)
  qc_samples <- character(0)
  blank_samples <- character(0)

  if (!is.null(meta_df) && !is.null(sample_col) && !is.null(group_col) && (group_col %in% colnames(meta_df))) {
    idx <- match(snames, meta_df[[sample_col]])
    grp <- ifelse(is.na(idx), "", trimws(as.character(meta_df[[group_col]][idx])))
    grp_lc <- tolower(grp)
    if (!is.null(qc_label) && nzchar(qc_label)) {
      qc_samples <- snames[grp_lc == tolower(trimws(qc_label))]
    } else {
      qc_samples <- snames[grp_lc %in% c("qc", "pooled_qc", "pool", "pooled", "qc_pool") | grepl("^qc([_-]|$)", grp_lc)]
    }
    if (!is.null(blank_label) && nzchar(blank_label)) {
      blank_samples <- snames[grp_lc == tolower(trimws(blank_label))]
    } else {
      blank_samples <- snames[grp_lc %in% c("blank", "blk", "solvent", "method_blank", "extraction_blank") | grepl("^(blank|blk)([_-]|$)", grp_lc)]
    }
  }

  # Fallback to sample-name heuristics if metadata did not identify QC/blank
  if (length(qc_samples) == 0L && (is.null(qc_label) || !nzchar(qc_label))) {
    qc_samples <- snames[grepl("(^|[_\\-.])(qc|pool|pooled)([_\\-.0-9]|$)", tolower(snames), perl = TRUE)]
  }
  if (length(blank_samples) == 0L && (is.null(blank_label) || !nzchar(blank_label))) {
    blank_samples <- snames[grepl("(^|[_\\-.])(blank|blk|solvent)([_\\-.0-9]|$)", tolower(snames), perl = TRUE)]
  }

  bio_samples <- setdiff(snames, union(qc_samples, blank_samples))
  list(qc = qc_samples, blank = blank_samples, bio = bio_samples)
}

# --- Plotting helpers (aligned with visualization plugin: ggprism + Prism/Safe) ---

if (!interactive() && identical(grDevices::dev.cur(), 1L)) {
  grDevices::pdf(nullfile())
}

PHI_PALETTE_SAFE <- c(
  "#88ccee", "#cc6677", "#ddcc77", "#117733", "#332288", "#aa4499",
  "#44aa99", "#999933", "#882255", "#661100", "#6699cc", "#888888"
)

PHI_PALETTE_PRISM <- c(
  "#5f4690", "#1d6996", "#38a6a5", "#0f8554", "#73af48", "#edad08",
  "#e17c05", "#cc503e", "#94346e", "#6f4070", "#994e95"
)

PHI_DE_COLORS <- c(up = "#cc503e", down = "#1d6996", ns = "grey75")

.find_viz_colors_json <- function() {
  cur <- script_dir()
  for (i in seq_len(8L)) {
    cand <- file.path(cur, "resources", "plugins", "visualization", "skills", "omics-visualization", "references", "palettes", "colors.json")
    if (file.exists(cand)) return(cand)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

phi_palette <- function(n, name = "Prism") {
  n <- max(1L, as.integer(n))
  pool <- if (identical(name, "Safe")) PHI_PALETTE_SAFE else PHI_PALETTE_PRISM
  cpath <- .find_viz_colors_json()
  if (!is.null(cpath)) {
    lib <- tryCatch(jsonlite::fromJSON(cpath, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(lib$Qualitative) && !is.null(lib$Qualitative[[name]])) {
      pool <- unname(as.character(lib$Qualitative[[name]]))
    }
  }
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
