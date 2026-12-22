#!/usr/bin/env Rscript
# Shared helpers for chromatin-profiling R/Bioconductor scripts.
#
# Rules for this toolkit:
#   * stdout carries exactly one JSON object; every progress line goes to stderr.
#   * a missing optional package is reported in the JSON result, never fatal.
#   * arguments arrive as `--flag value` pairs built from the declared schema.
#   * pure downstream: inputs are called peaks / counts / BAM / bigWig, never FASTQ.

# --- location & runtime -----------------------------------------------------

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(file) == 0L) return(getwd())
  normalizePath(dirname(file[[1L]]), winslash = "/", mustWork = FALSE)
}

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0L) b else a
}

init_chip_runtime <- function(seed = 42L) {
  options(mc.cores = 2)
  set.seed(as.integer(seed))
  if (!interactive() && identical(grDevices::dev.cur(), 1L)) {
    grDevices::pdf(NULL)
  }
  invisible(TRUE)
}

# --- output & artifact provenance -------------------------------------------

info <- function(...) message(sprintf("[chip] %s", paste0(..., collapse = "")))

fail <- function(...) {
  while (sink.number() > 0L) sink()
  message(sprintf("[chip] error: %s", paste0(..., collapse = "")))
  cat(jsonlite::toJSON(list(error = paste0(..., collapse = "")), auto_unbox = TRUE, null = "null", na = "null"))
  cat("\n")
  quit(status = 1L, save = "no")
}

.chip_tool_map <- c(
  "chip_inspect.R" = "chip_inspect",
  "chip_qc.R" = "chip_qc",
  "chip_consensus.R" = "chip_consensus",
  "chip_count.R" = "chip_count",
  "chip_diff.R" = "chip_diff",
  "chip_annotate.R" = "chip_annotate",
  "chip_visualize.R" = "chip_visualize",
  "chip_super_enhancer.R" = "chip_super_enhancer",
  "chip_motif.R" = "chip_motif"
)

.infer_skill_name <- function() {
  sd <- script_dir()
  if (basename(sd) == "scripts") {
    return(basename(dirname(sd)))
  }
  "chromatin-profiling"
}

.running_tool_name <- function(tool_map = .chip_tool_map, prefix = "chip") {
  args <- commandArgs(trailingOnly = FALSE)
  file <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(file) == 0L) return(paste0(prefix, "_tool"))
  base <- basename(file[[1L]])
  if (base %in% names(tool_map)) {
    unname(tool_map[[base]])
  } else {
    paste0(prefix, "_", tools::file_path_sans_ext(base))
  }
}

.png_dims <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  hdr <- readBin(con, what = "raw", n = 24L)
  if (length(hdr) < 24L || !identical(as.integer(hdr[1:8]), c(137L, 80L, 78L, 71L, 13L, 10L, 26L, 10L))) return(NULL)
  b <- as.numeric(hdr[17:24])
  w <- ((b[1] * 256 + b[2]) * 256 + b[3]) * 256 + b[4]
  h <- ((b[5] * 256 + b[6]) * 256 + b[7]) * 256 + b[8]
  list(widthPx = as.integer(w), heightPx = as.integer(h))
}

write_artifact_sidecar <- function(path, tool, skill = .infer_skill_name()) {
  if (is.null(path) || !nzchar(path) || !file.exists(path) || dir.exists(path)) return(NULL)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("png", "pdf", "svg")) {
    kind <- "figure"
    media <- switch(ext, png = "image/png", pdf = "application/pdf", svg = "image/svg+xml")
  } else if (ext %in% c("tsv", "csv")) {
    kind <- "table"
    media <- if (ext == "csv") "text/csv" else "text/tab-separated-values"
  } else {
    return(NULL)
  }
  stem <- gsub("[-_]+", " ", tools::file_path_sans_ext(basename(path)))
  title <- substr(if (nzchar(trimws(stem))) paste0(tool, ": ", trimws(stem)) else tool, 1L, 200L)
  desc <- list(
    contractVersion = "1.0.0",
    kind = kind,
    file = basename(path),
    mediaType = media,
    title = title,
    provenance = list(
      createdAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      tool = tool,
      skill = skill
    )
  )
  if (kind == "figure") {
    fig_block <- list(format = ext)
    if (ext == "png") {
      dims <- tryCatch(.png_dims(path), error = function(e) NULL)
      if (!is.null(dims)) {
        fig_block$widthPx <- dims$widthPx
        fig_block$heightPx <- dims$heightPx
      }
    }
    desc$figure <- fig_block
  } else if (kind == "table") {
    sep <- if (ext == "csv") "," else "\t"
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character(0))
    if (length(lines) > 0L) {
      n_cols <- length(strsplit(lines[[1L]], sep, fixed = TRUE)[[1L]])
      desc$table <- list(rows = as.integer(max(0L, length(lines) - 1L)), columns = as.integer(n_cols))
    }
  }
  sidecar <- paste0(path, ".phi-artifact.json")
  tmp <- paste0(sidecar, ".tmp")
  writeLines(jsonlite::toJSON(desc, auto_unbox = TRUE, null = "null", pretty = TRUE), tmp, useBytes = TRUE)
  file.rename(tmp, sidecar)
  path
}

attach_artifacts <- function(result, tool_map = .chip_tool_map, prefix = "chip", skill = .infer_skill_name()) {
  if (!is.list(result) || !is.null(result$artifacts) || !is.null(result$error)) return(result)
  cands <- character(0)
  for (key in c("figures", "table", "tables", "outputs")) {
    val <- result[[key]]
    if (is.character(val)) cands <- c(cands, as.character(val))
  }
  cands <- unique(cands[nzchar(cands)])
  if (length(cands) == 0L) return(result)
  tool <- .running_tool_name(tool_map, prefix)
  written <- character(0)
  for (p in cands) {
    art <- write_artifact_sidecar(p, tool = tool, skill = skill)
    if (!is.null(art)) written <- c(written, art)
  }
  if (length(written) > 0L) {
    result$artifacts <- chr(head(written, 8L))
  }
  result
}

emit <- function(result) {
  while (sink.number() > 0L) sink()
  result <- attach_artifacts(result)
  cat(jsonlite::toJSON(result, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = TRUE))
  cat("\n")
  invisible(result)
}

chr <- function(values) {
  if (is.null(values)) return(I(character(0)))
  I(as.character(unname(values)))
}

# --- argument parsing -------------------------------------------------------

parse_flags <- function(argv = commandArgs(trailingOnly = TRUE)) {
  out <- list()
  index <- 1L
  while (index <= length(argv)) {
    token <- argv[[index]]
    if (!startsWith(token, "--")) {
      index <- index + 1L
      next
    }
    if (grepl("=", token, fixed = TRUE)) {
      eq <- regexpr("=", token, fixed = TRUE)[[1L]]
      key <- gsub("-", "_", sub("^--", "", substr(token, 1L, eq - 1L)))
      value <- substr(token, eq + 1L, nchar(token))
      if (is.null(out[[key]])) out[[key]] <- value else out[[key]] <- c(out[[key]], value)
      index <- index + 1L
      next
    }
    key <- gsub("-", "_", sub("^--", "", token))
    j <- index + 1L
    vals <- character(0)
    while (j <= length(argv) && !startsWith(argv[[j]], "--")) {
      vals <- c(vals, argv[[j]])
      j <- j + 1L
    }
    if (length(vals) == 0L) {
      out[[key]] <- TRUE
    } else {
      if (is.null(out[[key]])) out[[key]] <- vals else out[[key]] <- c(out[[key]], vals)
    }
    index <- j
  }
  out
}

flag_str <- function(flags, name, default = NULL) {
  value <- flags[[name]]
  if (is.null(value) || identical(value, TRUE)) return(default)
  as.character(value[[1L]])
}

flag_req <- function(flags, name) {
  value <- flag_str(flags, name)
  if (is.null(value) || !nzchar(value)) fail("missing required argument --", gsub("_", "-", name))
  value
}

flag_int <- function(flags, name, default = NULL) {
  value <- flag_str(flags, name)
  if (is.null(value)) return(default)
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) fail("--", gsub("_", "-", name), " must be an integer, got ", value)
  parsed
}

flag_num <- function(flags, name, default = NULL) {
  value <- flag_str(flags, name)
  if (is.null(value)) return(default)
  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) fail("--", gsub("_", "-", name), " must be a number, got ", value)
  parsed
}

flag_bool <- function(flags, name, default = FALSE) {
  value <- flags[[name]]
  if (is.null(value)) return(default)
  if (identical(value, TRUE)) return(TRUE)
  if (identical(value, FALSE)) return(FALSE)
  v <- tolower(trimws(as.character(value[[1L]])))
  if (v %in% c("true", "t", "1", "yes", "on")) return(TRUE)
  if (v %in% c("false", "f", "0", "no", "off")) return(FALSE)
  fail("--", gsub("_", "-", name), " must be a boolean (true/false), got ", value[[1L]])
}

flag_vec <- function(flags, name, default = character(0)) {
  value <- flags[[name]]
  if (is.null(value) || identical(value, TRUE)) return(default)
  as.character(value)
}

flag_nums <- function(flags, name, default = numeric(0)) {
  value <- flag_vec(flags, name)
  if (length(value) == 0L) return(default)
  parsed <- suppressWarnings(as.numeric(value))
  if (anyNA(parsed)) fail("--", gsub("_", "-", name), " takes numbers only")
  parsed
}

# --- packages ---------------------------------------------------------------

have <- function(pkg) requireNamespace(pkg, quietly = TRUE)

need <- function(...) {
  for (pkg in c(...)) {
    if (!have(pkg)) {
      fail(pkg, " is not installed in this environment; use the plugin:chromatin-profiling environment")
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
  invisible(TRUE)
}

optional_package <- function(name) {
  if (requireNamespace(name, quietly = TRUE)) return(TRUE)
  info("optional package not installed: ", name)
  FALSE
}

require_bioc <- function(name) {
  if (!requireNamespace(name, quietly = TRUE)) {
    fail(name, " is not installed in this environment; use the plugin:chromatin-profiling environment")
  }
  suppressPackageStartupMessages(library(name, character.only = TRUE))
  invisible(TRUE)
}

require_diffbind <- function() require_bioc("DiffBind")
require_chipseeker <- function() require_bioc("ChIPseeker")
require_csaw <- function() require_bioc("csaw")

# --- objects & I/O ----------------------------------------------------------

read_object <- function(path, expect = NULL) {
  if (!file.exists(path)) fail("input not found: ", path)
  info("reading ", path)
  object <- tryCatch(
    readRDS(path),
    error = function(error) fail("cannot read ", path, ": ", conditionMessage(error))
  )
  if (!is.null(expect) && !inherits(object, expect)) {
    fail("expected ", expect, " saved with saveRDS, got ", paste(class(object), collapse = "/"))
  }
  object
}

write_object <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(object, path)
  info("wrote ", path)
  invisible(path)
}

ensure_dir <- function(path, fallback) {
  target <- if (is.null(path) || !nzchar(path)) fallback else path
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  target
}

.parse_seacr_or_consensus_bed <- function(path) {
  all_lines <- readLines(path, warn = FALSE)
  data_lines <- all_lines[nzchar(trimws(all_lines)) & !grepl("^(#|track\\b|browser\\b)", all_lines)]
  if (length(data_lines) == 0L) {
    info("empty BED file (0 peaks): ", path)
    return(GenomicRanges::GRanges())
  }
  fields <- strsplit(data_lines[[1L]], "\t", fixed = TRUE)[[1L]]
  n_cols <- length(fields)
  is_seacr <- (n_cols == 6L) && grepl("^[^:]+:[0-9]+-[0-9]+$", fields[[6L]])
  is_cutandrun_consensus <- (n_cols == 10L) && !(fields[[6L]] %in% c("+", "-", "*", ".")) && !is.na(suppressWarnings(as.numeric(fields[[10L]])))
  if (!is_seacr && !is_cutandrun_consensus) return(NULL)

  df <- utils::read.table(text = data_lines, sep = "\t", header = FALSE, stringsAsFactors = FALSE,
                          comment.char = "", quote = "", fill = TRUE)
  if (nrow(df) == 0L) return(GenomicRanges::GRanges())
  starts <- suppressWarnings(as.integer(df[[2L]])) + 1L
  ends <- suppressWarnings(as.integer(df[[3L]]))
  ok <- !is.na(df[[1L]]) & nzchar(df[[1L]]) & !is.na(starts) & !is.na(ends) & ends >= starts
  if (!any(ok)) return(GenomicRanges::GRanges())
  gr <- GenomicRanges::GRanges(
    seqnames = as.character(df[[1L]][ok]),
    ranges = IRanges::IRanges(start = starts[ok], end = ends[ok]),
    strand = "*"
  )
  if (is_seacr) {
    tot_sig <- suppressWarnings(as.numeric(df[[4L]][ok]))
    max_sig <- suppressWarnings(as.numeric(df[[5L]][ok]))
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
      score = max_sig,
      total_signal = tot_sig,
      max_signal = max_sig,
      max_signal_region = as.character(df[[6L]][ok])
    )
    info("parsed SEACR 6-column BED: ", path, " (", length(gr), " peaks)")
  } else {
    rep_cnt <- suppressWarnings(as.integer(df[[10L]][ok]))
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
      score = rep_cnt,
      replicate_count = rep_cnt,
      source_peaks = as.character(df[[9L]][ok])
    )
    info("parsed nf-core/cutandrun 10-column consensus BED: ", path, " (", length(gr), " peaks)")
  }
  gr
}

import_peaks <- function(path) {
  if (!file.exists(path)) fail("peak file not found: ", path)
  lower <- tolower(path)
  format <- if (grepl("[.]narrowpeak$", lower)) "narrowPeak"
    else if (grepl("[.]broadpeak$", lower)) "broadPeak"
    else if (grepl("[.]bed$", lower)) "BED"
    else if (grepl("[.]gff[23]?$", lower)) "GFF"
    else "BED"
  if (identical(format, "BED")) {
    special <- tryCatch(.parse_seacr_or_consensus_bed(path), error = function(e) NULL)
    if (!is.null(special)) {
      if (length(special) == 0L) info("warning: no peaks imported from ", path)
      return(special)
    }
  }
  info("importing peaks ", path, " as ", format)
  peaks <- tryCatch(
    rtracklayer::import(path, format = format),
    error = function(error) fail("cannot import peaks ", path, ": ", conditionMessage(error))
  )
  if (length(peaks) == 0L) info("warning: no peaks imported from ", path)
  peaks
}

read_count_table <- function(path) {
  if (!file.exists(path)) fail("count table not found: ", path)
  separator <- if (grepl("[.]csv$", tolower(path))) "," else "\t"
  frame <- utils::read.delim(path, sep = separator, row.names = 1, check.names = FALSE, comment.char = "")
  counts <- as.matrix(frame)
  storage.mode(counts) <- "numeric"
  if (anyNA(counts)) {
    fail("count table has non-numeric entries; expected integer read counts")
  }
  if (any(counts < 0)) {
    fail("count table has negative values; expected non-negative read counts")
  }
  info("count table ", nrow(counts), " peaks x ", ncol(counts), " samples")
  counts
}

# --- figures ----------------------------------------------------------------

save_plot <- function(plot, directory, filename, width = 8, height = 5) {
  if (is.null(directory) || !nzchar(directory)) return(NULL)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(directory, filename)
  device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  if (identical(device, "png")) {
    grDevices::png(path, width = width, height = height, units = "in", res = 150)
  } else {
    device(path, width = width, height = height, units = "in", res = 150)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  info("figure ", path)
  path
}

show_plot <- function(plot, name, figures_dir = NULL, width = 8, height = 5) {
  if (is.null(figures_dir) || !nzchar(figures_dir)) return(NULL)
  save_plot(plot, figures_dir, paste0(name, ".png"), width = width, height = height)
}

show_plot_fn <- function(draw_fn, name, figures_dir = NULL, width = 8, height = 5) {
  if (is.null(figures_dir) || !nzchar(figures_dir)) return(NULL)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(figures_dir, paste0(name, ".png"))
  device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  if (identical(device, "png")) {
    grDevices::png(path, width = width, height = height, units = "in", res = 150)
  } else {
    device(path, width = width, height = height, units = "in", res = 150)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  obj <- draw_fn()
  if (!is.null(obj) && inherits(obj, c("ggplot", "gg", "trellis", "Heatmap", "HeatmapList", "grob"))) {
    print(obj)
  }
  info("figure ", path)
  path
}

sorted_levels <- function(values) {
  unique_values <- unique(as.character(values))
  numbers <- suppressWarnings(as.numeric(unique_values))
  if (!anyNA(numbers) && length(numbers) > 0L) {
    unique_values[order(numbers)]
  } else {
    sort(unique_values)
  }
}

# --- shared chromatin analysis helpers --------------------------------------

resolve_sample_sheet_path <- function(data_path, sample_sheet_path = NULL) {
  if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) return(sample_sheet_path)
  if (!is.null(data_path) && grepl("[.]csv$", data_path, ignore.case = TRUE) && file.exists(data_path)) {
    header <- tolower(readLines(data_path, n = 1L, warn = FALSE))
    if (length(header) > 0L && grepl("sampleid", header[[1L]]) &&
        (grepl("peaks", header[[1L]]) || grepl("bamreads", header[[1L]]))) {
      return(data_path)
    }
  }
  NULL
}

harmonize_seqlevels <- function(gr, target_seqnames) {
  if (is.null(gr) || length(gr) == 0L || is.null(target_seqnames) || length(target_seqnames) == 0L) {
    return(gr)
  }
  src <- GenomeInfoDb::seqlevels(gr)
  target <- unique(as.character(target_seqnames))
  if (any(src %in% target)) return(gr)

  add_chr <- ifelse(src %in% c("MT", "M"), "chrM",
                    ifelse(startsWith(src, "chr"), src, paste0("chr", src)))
  strip_chr <- ifelse(src == "chrM", "MT", sub("^chr", "", src))

  n_add <- sum(add_chr %in% target)
  n_strip <- sum(strip_chr %in% target)
  if (n_add == 0L && n_strip == 0L) return(gr)

  mapped <- if (n_add >= n_strip) add_chr else strip_chr
  if (anyDuplicated(mapped) == 0L) {
    GenomeInfoDb::seqlevels(gr) <- mapped
    info(sprintf("harmonized seqlevels (%d matching target chromosome names)", max(n_add, n_strip)))
  }
  gr
}

load_sample_sheet <- function(data_path, sample_sheet_path = NULL, build_dba = TRUE) {
  path <- if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) sample_sheet_path else data_path
  if (!file.exists(path)) fail("sample sheet not found: ", path)
  sep_ch <- if (grepl("\\.(tsv|tab|txt)$", path, ignore.case = TRUE)) "\t" else ","
  sheet <- utils::read.table(path, sep = sep_ch, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "", quote = "\"")
  required <- c("SampleID", "Condition", "Replicate", "Peaks", "PeakCaller")
  missing <- setdiff(required, colnames(sheet))
  if (length(missing) > 0L) {
    fail("sample sheet is missing required columns: ", paste(missing, collapse = ", "))
  }
  sheet_dir <- dirname(normalizePath(path, mustWork = FALSE))
  for (col in intersect(c("Peaks", "bamReads", "bamControl"), colnames(sheet))) {
    sheet[[col]] <- vapply(as.character(sheet[[col]]), function(p) {
      if (!nzchar(p) || file.exists(p)) return(p)
      alt <- file.path(sheet_dir, p)
      if (file.exists(alt)) alt else p
    }, character(1))
  }
  if (!"bamReads" %in% colnames(sheet)) {
    info("note: no bamReads column; occupancy analysis works, but counting/FRiP need BAM paths")
  }
  dba_object <- NULL
  if (isTRUE(build_dba) && have("DiffBind")) {
    dba_object <- DiffBind::dba(sampleSheet = sheet)
    info(sprintf("DBA object: %d samples, %d peaks in binding matrix",
                 nrow(dba_object$samples), nrow(dba_object$binding)))
  }
  list(sample_sheet = sheet, dba_object = dba_object, sample_sheet_path = path)
}

load_peaks <- function(data_path, peak_paths = character(0), sample_sheet = NULL, sample_sheet_path = NULL) {
  paths <- peak_paths
  from_sheet <- FALSE
  if (is.null(paths) || length(paths) == 0L) {
    if (!is.null(sample_sheet) && "Peaks" %in% colnames(sample_sheet)) {
      paths <- as.character(sample_sheet$Peaks)
      from_sheet <- TRUE
    } else if (dir.exists(data_path)) {
      paths <- sort(list.files(data_path, pattern = "[.](bed|narrowPeak|broadPeak)$", full.names = TRUE, ignore.case = TRUE))
    } else {
      paths <- data_path
    }
  }
  if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) {
    sheet_dir <- dirname(sample_sheet_path)
    paths <- vapply(paths, function(p) {
      if (file.exists(p)) p else file.path(sheet_dir, p)
    }, character(1))
  }
  if (length(paths) == 0L) {
    fail("No peak files found. Pass a directory of BED/narrowPeak/broadPeak files, --peaks, or a sample sheet with a Peaks column.")
  }
  peak_list <- GenomicRanges::GRangesList(lapply(paths, function(p) {
    if (!file.exists(p)) fail("peak file not found: ", p)
    import_peaks(p)
  }))
  if (from_sheet && "SampleID" %in% colnames(sample_sheet) && length(peak_list) == nrow(sample_sheet)) {
    names(peak_list) <- make.unique(as.character(sample_sheet$SampleID))
  } else {
    names(peak_list) <- make.unique(tools::file_path_sans_ext(basename(paths)))
  }
  for (nm in names(peak_list)) {
    pks <- peak_list[[nm]]
    med <- if (length(pks) > 0L) as.integer(stats::median(GenomicRanges::width(pks))) else NA_integer_
    info(sprintf("%s: %d peaks, median width %s bp", nm, length(pks), if (is.na(med)) "NA" else as.character(med)))
  }
  peak_list
}

load_bams <- function(data_path, bam_paths = character(0), bam_dir = NULL, sample_sheet = NULL, sample_sheet_path = NULL) {
  paths <- bam_paths
  from_sheet <- FALSE
  if (is.null(paths) || length(paths) == 0L) {
    if (!is.null(sample_sheet) && "bamReads" %in% colnames(sample_sheet)) {
      paths <- as.character(sample_sheet$bamReads)
      from_sheet <- TRUE
    } else {
      directory <- if (!is.null(bam_dir) && nzchar(bam_dir)) bam_dir else data_path
      if (dir.exists(directory)) {
        paths <- sort(list.files(directory, pattern = "[.]bam$", full.names = TRUE, ignore.case = TRUE))
      } else if (grepl("[.]bam$", data_path, ignore.case = TRUE)) {
        paths <- data_path
      }
    }
  }
  if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) {
    sheet_dir <- dirname(sample_sheet_path)
    paths <- vapply(paths, function(p) {
      if (file.exists(p)) p else file.path(sheet_dir, p)
    }, character(1))
  }
  if (length(paths) == 0L) {
    fail("No BAM files found. Pass --bam-dir, --bam, or a sample sheet with a bamReads column.")
  }
  missing_bams <- paths[!file.exists(paths)]
  if (length(missing_bams) > 0L) {
    fail("BAM file(s) not found: ", paste(missing_bams, collapse = ", "))
  }
  has_index <- function(p) {
    file.exists(paste0(p, ".bai")) || file.exists(sub("[.]bam$", ".bai", p, ignore.case = TRUE))
  }
  missing_index <- paths[!vapply(paths, has_index, logical(1))]
  if (length(missing_index) > 0L) {
    info("warning: no .bai index for ", paste(basename(missing_index), collapse = ", "),
         "; counting and FRiP need indexed BAM (samtools index upstream)")
  }
  sample_names <- if (from_sheet && "SampleID" %in% colnames(sample_sheet) && length(paths) == nrow(sample_sheet)) {
    make.unique(as.character(sample_sheet$SampleID))
  } else {
    make.unique(tools::file_path_sans_ext(basename(paths)))
  }
  list(
    bam_paths = unname(paths),
    bam_files = Rsamtools::BamFileList(paths),
    sample_names = unname(sample_names),
    missing_index = unname(missing_index)
  )
}

# ENCODE v2 blacklists (hg38: 636 regions; mm10: 3435 regions; Amemiya et al., Sci Rep 2019)
.blacklist_b64 <- list(
  hg38 = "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",
  mm10 = "H4sICCF57VsAA21tMTAtYmxhY2tsaXN0LnYyLmJlZACFvUmubkuvHNbeHoWGkHUxAzfsjt05f1MWDOkBgiQIBgzP3hEM7isbOBnrPeDfBE7c9a0iCyYZDP6H//Tfa/kpP732OUr5+Z//7T/+p3/3v//bf/wv//4//7v/7f/8j//2X//L//QfAtJbPbfw714Lf/+X//p//7v/9d//t//27/+Pf/vP//Z//T+/qLlXoFbb+4ka9dZa4u9+X2ss3FOJv/7WxgayxN9+HXCWg//n32ueYc5TeHf4a1CrndpK/F3b/ejaowRwj1YdcPe7+BjA3WOBq3feGP6aG9znXN7Yxp/pLnfqGHxtp078vAO2NQjA39sssJ/GL3ZGGfbLnXnjSmcVXvrxJHhrtREGo3d7wVrmigEI43b72LViRPNiMNo471/HKKwncKPEB3rhxo0RQaPbL13rqq0HdI32cZd41zOgu1Tz662tFbjWtv+M+Okz44EaRpyH4m3rmWB8PNOY+JgljL0/oGvEi4Sxxnw/07i41SLjdHvJWUYsJTDOx43OiSkb0NmHHcdAcG7TWKPaOYnPtGKawdh1Wege98YN4D+odu2oZ+L/iozjH+uOpjcA435AZz/xXu/E4vp+/3dvzTusR/6ZWhkztgcYq9g31TCg4v3DqGb9wj/vMwPXq5/KjdOoFRnXXXLjmoHb3Sw4uFaPuQZjffw0bzN+mr/9BdVW0Vq75QPaV3xDrEy72ZGPea8BD+MW8+wN62F8oXY/xnIb68RYhnHrexvHunQr32KbtcSq+8ItPrGMa177vOvoend3g8OqUeP+1sL2+8Zh5+3xbWBsP373LbG30bj+22Cca1wePIu/6m0jPBIa9wNKbEBvL+ad3zt1oxfrjPV2epna0GF8rMgYQDN8ABh3vr9k5xY4Azdq/bgkh1CRsd+LTK9nx0eHoW3JXPLKM+NHLe/xgX/u4fp0Lkt2g4NXu5cuWeWzGOiQs9LbbNe/efiGsbzAmNtuMb33cLvC8G4fXJ/bBMUm528A63ssrR3Dr5qXP+B0xo0ObEoGR68qfhqPM+306PTF4zXRff+CrhjqNLwT3de8sbrS2G+XAcumdgIa57009I21OK4H49oFtu99NZr2adUPkX3h2QQU/4WfHnB9NZbp+35AF64n6PAOSz9bCyyM0/wbxWPH1gZjLv+d4NfG56Fx/RvggU7QvYa9ASwgmBwljOsn/qCjHkdB/CdmmI6O0yfvD8bu/pKjyZmHMYd9/3Bsa6wiMDiknr+O3S3OETSOP7Fibqw823Y//Ogrh+8LY/sD5OAlddV08Ax0a9jj4tWfQOADaHLyc167mgIxwrWDsYc5/++1unB4Nv/re4+E7nk+oPBa4uvj6OvdVXymHqs9jPnxpuCzbUHXaR56T1PE4h6tQiYSUVpsJjD6tAMAZ4QS2w2M6hdUHifiHcE4w97rLG32HdB2/fSfOHSHN0bj615nC+9k0vfwsRgcu1e8ARyw2wcUQyDiNnWMY0cgELt0Qff4uOo58bs0zLSeDQ/F0UTjWty5wtXhR+qEB5GXxJnZfyc4g/EiYRzvcU3s0roBRuHMjQ4cVeLNj9Y+3jxOdTE9eE68b79wMrIWQwRHAn+0wZF6xk5Ow/vEE37jjAeaGycMDz0jTio0tn+mhfUuHh+HkY8xumIXD6N9DLyF00BEDWFsP0l2kSPJx+t+mcDhL/Y7GMMHQefuLc5gMPrHY2FJ1Szd42Prx0DasaLDOB/zCcBYHycdaQ898CfjDdAD8NDbTzhdMO56O3TzYsrFsMK7be842SpD0U4ay069hTNRONGLi9nb68AWvuOfafjjxgIuvg2MGoG1xyXp4Z/Azer33NVP74LGVuqgA/5TPFC4kRY64ZHzLcLYzc7SmM4joNijfSh84ibj8Tmz7Mhf/PCCwj0135ORn8Ct0f0asRgtiBuFP+PDiZhIPbxzhlS8b7oBiAMJjOWXfThFJyYxjHtM5L6WGs47jfseJRtjKPwcGsPhGJ8JHE4S/mnquhH5ouFusTGkQVzrddh3CcSMh4Chs4GBDgXt9+9Z20CxF8c7guHjIJvr4g3o/ojtYOnEuamEcfwBbnOTjTeAp/q4gTGwJBcZHzcA1z0ORTC2dyHhYCtyAEPrlIGeHKMjXR2TW8IqwgeHMX1ABOfiqWGF0+59n8k54mK6wWjmTL55zi2BWx95CXj6PSKAND7mJ35RYwrunlnFN8ZbzA0Y0x9y92UcLKBdwbi/X5IjKLYiGNU/0ClXSQkY1yx3cAFXRDJhXH+XcQRSXu9e7xKdNiNaR+Pj4AjEDjeUxvRZQLpXJ6C5hJuEYVe8CobWlcfjd+wbcUkY5/0xT8fwjcRix+d8H0ThNM4Idx6GxN9D82DiLuHG7u56mOLxIgdzO2/cHDU8PxrXXI8efbwXunf+w8DxLbrk2f5Ef7D9hrNMY9oV+dCnCyiw5z3HD44+4djQOO+t6HBIxPU4eO0CezC+r6D3I7NySxvhJcGY/oR6efCfRcZ9f/FbsLy2IsPsrbfyLFdkLDvLsE21cGlgjI8HgksT+x+M6te3i5EZn5vGfa8cd2CfFI7hRn/Jk88+zvbJVKzTK74njO1XjruqYuEwVnu7FvhnLQE03BfCjAiPn8a1o/hipZqCZsr3dck9w4WGsapd3O4+mpmXG4cfcqfL64Ixur/RA0+hBhTHFJ/ELUzIR24YlpI2Btzg8+6Slj92A3JmvHhaq3p+QmyuImfwrPJxz9gvlVCndT5u4zeeQetjrwFkKSVE63jWCc9gfelt9PtFwCgDrqDAsHwyFhB4sLpnWD60A8hUnoqWJvGLAIM1KLY7WvvriwB69Srwiv1l7z9smVJMphf/Xnd+uFlPfUeCSMDR9hOWiavhSFJ/f33hjOCJEAUnx6YxCa/7g+ACSNs1wbN/DLM1Ww6zNft8rw61YFUUGwNWNwlv/PtMzhCsj0MPIGfEpkXrg8EGCFeeAOP6y32y22rTc8HyoQ5Aep16Y7c344ExFj1qXvZ+RGPhKHKMFVnV0Zc4Aod4ThhhH6wkfKlczWpRUuJ52drk2YblIykMyNSuy7bSPpg5gMw+EzyPeWMYNOIJhNU+mGFtHk00fLyPFDshSlpXklCaYfLguRRxDsvsqrXi625x00b9CKEDkjyasD4oWpULvu4BlveVajCudBtTkR0Hxk68RL1bqxrmSJyeml4vrA/2FyaNFrCwfMq/4l3tvAel0i0YJ8Khp8Pp1MeACdEpk9b2J/3KxVk0vHraNkcL/DvuUjcM64OxxyT5HgkWq+R12buuyGU82NS3n4dpc/cQD7HQ87I30DBwY1WgNdwnbiRV7kQ6jxj/Plek3mkdH4/kOqL4AK0PPhohSwRPWv6cXjFxR9VtiBDnwX1o04S1PwihynGG9bFQt3aUhAvLZ6Rr46FaYBId/Mhp8GMT/BsGc+C5xQyFpczw6+nGKlNfGeeZagYk2Wzyk2kts783UkgTuY8/zXCdrlfgyVjIF3jdkuDtSSRMiy7RLvH32hm09857iBicv+zl1A3wJRHyA9zP0evFdm8olfz30Usip086A7L7yHvIncOBb5Nf1G4y7R730OMEVGRNn9IEpF/NoI4Dw8e86Fh6tV/0gnlsrlx/gm/mFv76MzN6B+fQJVUA7Dp34e98rXVAzdmU9JzPmEv9WVU7Kf6e135QGRqOdWonyex5a1ipA4Cx9+Ru1x/yKhTPPM+gK1BdtMMDt8vMIABviRGLbehJWK44i5eYBHfLmX2gjsig97yTJpVn36kvzxOzGdaE4no6Au/9jCJWemlna8dtd5pls3LfENOKHGnn/RA69W5g1GesM3CraiGe60miIm7PXAWxJ9qvAsSUz9MUu3fQK0JI5WHL3CWGoeoYMA6drwzobMl4n02Zz8cl8XG0EcJwRwBCe9Ovr97dAYDQUWPS0XABFUJxEo4Nfk0bT6usDSixPdBwqTpADzbTeKOnj4/vdJIOR66ti7pWlgSkT3Sxp73WXOKwQ6rc4JQnp7v+tCgbKSWMZl8+EHurhqCLTfKGtt7iYnSHzGjCP98pdv6Qf/PCzT5EzZ/KQT1wpAkH97u3+cw/EJcEHxh2PwJ0zBaeNY1nFq2SYy/+A5al6ggmhJKHGlDM4PcSh9Pj1dNwPzQeLaCMoIpKP4fzXwDFeFBFxKnF7BB4LStCnI2sUvNtmI9LEr1y0++fvrHpEDrfaaRKQryO1p1nePs0HcfJmDo05nukYS6uJGeX9UxyAjeCbUrG9bKFSoBiS46HoOFdj8E8Y1BPSxuOekroUhBrZCDtcaOYVgpwj5LHdnNJ+IrBEC1XhK03lLuZSL9ZxPiGdpwugqIK43mMC9xZIv12WzhJaHqoMNaTJEQcWeaBW+cZVqlBCA4XgjQqMzgGBnpLDm81OxX++UaQcyxSHd+4HfnFYLp+fZszFIkcZ3bHMyf06v0N1hEZr7OMEd4LDJtKqMHcTId3TMfwD9d4DdEx13W/PrKsgOuQY/kSitOkoPP09+eeJDqIktiGWdXxkY/otb/VCO+fxsgVHxGGH+dkl4nphBPGk18abnyJjQKGqtheuHnDF6Ox3usvE7sxrXDILC6lACimS3xGGNuM34WPHO8PxnbBNUKBjLvkOvj2M9bYovcsLIbPMqIaLDRdLzirb9xa2mxgdJdhI/SOWNZgzCcXCjhMwliAYOxnORoOTnjLkctlWMzsTszviAOEU4xZfTa8udiTYZxn8ga4nuQFGsbx31ik4s3B6M84SeAUYsQnbk9KJnE5B2B8eMg7yK0BneMZS49D6hniPB03V8j+OMliWubTbVUzlTDM6Nr3aMmjsd8rCf55ixYHw17vyofbpLm9X+GpU7TfE1XLbxyOi7HAsULJJT8JTXowDfOqD3yjcA9gXL+CwY9p4XbB2GZbPdwwgh0zy/KHm4On1YPDKfaHm8M4dlJP6lNOInBrJs5WTka0QWwgXtq7nGS7D1FPZvU+NC6qMz0Md14lWTHmDQ3zhVioGtsR4/hmHl4mjUVRKcM4UhiJmlMXi86xq/fFqSuuBKO5UsRKuokIujSMm08mibgXq1haPgM4CqfCWCqOeFwS3zlOYTT8kQlTNUuJw3rmTYjEpTK3i0O6Pwvhw1yF0yrm0jCPj0/TukLEsMaTH0PkKi3JAKsoK2NuAN7+yLx5u64IOsB3KKcJ681fi4gXq2cCyaH1cQ/YFWsmuJln8ODTt6I6HPvm/Ih/h8OoRztwv98ThctDTQoHqWIfd4vN7WQmurRhPgS/VOYo+fX8c9Vaf3O1zKG5KCHTUb856z7MmKE0SdcNKDtmkEdvKCyXsqnKg/8mrEt1UXqCcRhYmS8e72p8Iuc/Sc84OTjkqimlMpdlKAZ45wiHtexlWX2QsisZF3oit0JqtK59qJ00n0qegYk614rTVSK5fL7X4Uo+WSY+yHyyyJm0jYbTvKu3jZAyZnVmMMv+jj+XTOvAelZcB7Lf3ywqHEIXgK74rIoB11WfxOlAXlX9UPfnOIJWY9ql2CKiRlWDphhOdfmZxlLkrDOujvsOYMYBMe0d3xTAHWyWHxalmTfeWDGpwsWyXESqsSInXt2azX1DALWj4m91yabGsoSd5QmO5NBI4I/vh7+Ou9eCQy/3tjvHv/1IHoFMZCul0WJH0njEx3ZHS0Lv+l2Wy/BXxWqozQYD050Gm6SaRKyIiiAHhSMlChyJDf4GcNqJW6ThfK5GZaO2UuKo+9FZGayN5YsFpv4GKHIWs5eJaeOTA4pFUYnTtYfLjgO6q/YNGFYxgNCWPgcMVz/VItGhbZx5Q38D56iykaJ1jhwM6O3Jk7vD8joIHSOh82M648ArBTwYNtDZQmZJHLW7bd06oRmzYTGuIygTetNNJU3PXrWRSqzESyt+TQGiRYQXxnV8L0Dr1XZP41mOHDjpGrR4OntJ0vLi11tyOh6XxJlkSRPpFpfNBpSlPJH56a05jjGhTZSUxt3bv9HRgiUFo6+nU9BCYKkJt5vzygCd81blf6au/bgkuYiZ/LFkw8ZczlRKaUeFnoOekVJPMMYH9Gpy8iN8QG8XfyXWCDuhOxb1eJHYy6srJmpkYbQi9R0slO9Rgg8epOYwXLVhozjPiSNXZ8zw/T07UzUh1YJDjF9NWfEUz85L+9GEVU/ficuf36U6Y3jxTFjL/LqXKZDIRLVnLK1R8ufEIbvPU93ZCdBVVJTGTINjGBEKxzreKNMCL1ecuDt/BX2mXx36yf2JhqOw0c/r0nWDcZymBqHcdwMKT86+fFVXB/TY8ubwH1WGRMMP54E1JB58kED34ZUuUVUGM7p2+JGKFwv5oKyUvwFmw0KuFd/qw9vtyfKAcRzDF1DmH+MNcP214x/u6dK9wot+qpMBR5GCSNvNvR0dhdA7rjJ3d7k620apnBKUABp+mcABrClluYslURLatIPRcPQiQntLVZ3eXTSS0CVRAxp+ex47UmKRQ+wuu0zovTMPMR/+LOPz4SXTcKXOgN6ackm3TnfGJ5TkiIA2q4FEaFLBYVi+CU9c+4TvTcMffGZw10vkMT92ytmq1inSNFzshNAMncGw4SNCyekI6Dze8ZvSfy1hPKNixF29KdJOvJM04aEr8clMkv91DP34URjD+71Yd/OZZlvPKAdwWHVTWqXWJyWJOJzGI+cqUV330zjBRAICxvTTn1y51IC51bszk/F9KaD07pgIhC5pCTGS7QhChB4lNPG/y88+XLLrBm55UyaIIxUxcKQ6+0vyIBnQtl0GP6BXL/X2r+GM766XCsPVt7YfPLD8JBi2ro/QqUMRjWVvgEMqoggrqvA8tJ0reZd2/a6ycNoMX4GG9xVWzaJmGNsv6qulRBiM692KReJTiMG0e/3yC6dDMrA0fORh9SbmOE6yzUceVt+SvoMxPsJTnTLhAcV/4aEU4IpPMFN2xEBZTRfQU/wOyLiHlHNWavi+oVjUdK90Vfx4xbIXriWM6X0ArD06dywqpPqvtY/ybFSucSVAgFI9I27g7OrPIEDoI4Xe73tlhScnCh7lcD4GK35bYkiXn8JBd0lR7VDOeW9Um7TqSL7XzES/cFMCbLtOqx/SKF+j6DYN/5F2W6KGwhj+2XH8UDIfxsfRe4ecYUD39rOPNVK616FCMAtVif1m4a9dqrDt5cufnjEI6E6ZVhof73VLhArGqB8va09lpVlz7/K9DDs3nasw9rffWOjRiYABw0cTD9Y/1RSwVNu+LKwk4nudcquffSRqlF/Ghl8AT73JcWhlPbMhTQQM0SuKLUFhOH1oX6Xhg36HcppRobGzovzx66HaQxzrje1AORSlEbS+U+jENVVcHzJHPi6Jw2l8pMPameclb1TRlZThsGOUUUlpa9Sx/dn/kngayg3kkb+ygMQdBVso8OHnHV0jXZKVBvYL3T5VoRrC7f5G+1WPFBjTh5DvaJoY7Bfg5x3GvJQSaXh35g5SBwK6q3eS4KFIchtDwOopN9bz9Ai7wfhYz3jN1ONYHz7KPVXRARp+NlN5Rp8Axkceo5Qh/f2w/IEKkP2rfcD85geYhE+B65gfKYpSz6+oRP06gjMten+LnI5l3RDcx0zeCXZEf2iprOXIB8Qn9COiRrZbBJHZFWxx4CGVhrB80ByQmS1EaPkoAwUrWpJa5up+aFJ+QYI3tD4OJiHgq8w3raekX4uUZc1uM6V8vTdsscnCiWL9j/wlxQey+myqEtCBsS2nFMLpT4UFIvtoqYPQhxWLIRgjaKQEwLSVwwG+avMQ1sfgpLbQ/GWBfD7d2llkVrEWOjERgk/P8mymHb2rxHTyTcELWI6bRTAGhcRiaLn2LgGeMwUyeMb7AmfIltYHOYIn5pwjrVRbINeDbNGdv9qjO0GmQBwzsDObIUn/8XXF7GGAv89a0s6QpyKPezs9pv4zqyqw8dd9zf6zl8if+OuyLp18iNjRKElnH5mi69IivM7j7NiaUirsTKfs1EVCTDbieXZ66Kwl1yJVKShtvzFVbOP0AmO7iBehJ5s+4du47AyhMWgDej5uYGQnmzoyM/54JrxN0RyoPvc6GHZ2+xFNjg2/9mvxBa7n+Q2GRKQfuFnU7qaR8WVWPEDXELGFhh/lDaerWBtbiLB66NHpsVGmwN8AxTgivw3jSRLu7FSi+u+I9XxM8CaxjGhZYmcQk0xFSc5xXSyis8XIifWSql9uo+5MGd6hnKBfYwHFWqDWFbvYLaRHmw3lORmbfQVPe+TjppJsbDPhLjlGVh8M7kj21wccDpXbSbXDrV9l/erxb9vJCVBpglNHoH3cwCprx3mEin6OLwZoS1mKRTGS95jiSTyjkcMmOTv1sKXDBuM4zlZnIdDOIqNznOcMKPW8VOwDl+f9SXFkEd2QhhOi6SxQaVKeZc2fnSd7RFRLSr0uycCdJtt8sV7NxU06QywqOKDh9wa2zkiB3jGc5COgVGhV4crcLsDZfygKsKRqi1OJnX2nDIXOYVznTwMKJ+sqyDGGE5QGdFa5eodVhfYNnFV1BDqUPrDDiu2AWoqiVlf63xm2aJKtON2q8mMfZ+1ynGAbh+BzBHIjU1CiZw7pfUl2jolLklpkB+tlcyeVaVyriwroSFrNpYqsvwG2TNJRu9nWRXRjUiSBDVGehK3OAg15GlQqdpFTOjxwVvMsBevD6cD+nKcTWs9KsB7ae7/1FyyqfS8WkYOUf0QJQ5e9CvBOdUFYH4MlKgNS166mWI8DDzmRsDAO3u4Kz3v7V3dkfmzuOMXVndz7Xq1aRYDb/pWV69VJuBA82SAnwIyRftzG3P/ov2EZeztt7KWqCtGw/B6P41AVkYt0/P51wyROJmN/Ve9nEaLMUBy5/HmBYVLp2/PINZ5Faz0qAFqqsbDaxCxh40el8madH2yMFUN3+MqlEaepTGW7hP/4mVel8vSYzQozfnjgjm17W08QwKugKzY4N0hG6MSLjm6l8ge2nzIV6a/uSApgU0sy/HW5q8FNIn6SqtgvB2hEcE9xBgZ17PvmOS7DSfU+ZZpGlBqlzGCZLhk8qPOTKrdUdTdDHVDSwXTi6uPjqnMoG0TDZU0HW+GmZN4HdSKgIrnBGE71EtAztOozvOnmGaC3TS0NMNyZIqC5RsJwp68RPHEduUntNqvCYOtaKSnQcFsloWdnW9xznLjAoEiNSFYtIpoeerVXsf2r8ysG+cIqJ6fqnJ9POFSIadl+uyy+obfIoaXxXMaJ67+tUo3OymCtj34RxnTUlcF2oVVNK7nW23nfW80unK2+/RTgegrP9phZBpfBDhrPCAZws4lRCeM4X47QLZ0ltuD0n6ev7ADdGX2wo46ysIJyH3+vZH0vHfVhvDWSgWNlUHwedqqwIyP0nAVtVgmH0KFcamd61/w6k3RxSWqM+Xd0t2oeaHxBb4k8IQyryItdkwmMYB/SNXy5ZMRlsy4q27qIK3fsmq0KMfb87kWhomTfno+9YYwq1i+M6RxuQpvEw8g+9ssddWGkhzPmu+RjkJ+r3n8wbD6L0KOaQRqupSegq8kfgLHdETK8G3UCGjzK2o154ovGaydBxmWWCV3Z0pBq5fax2J6wiVA6qzsVELrlqMJYLu5PaEoawvgY1FhvWrj5WH76M7UNXK8jnIgZMSd7SYrD6JJju6ozQmd29iOz7b0+Tha1iqc5Pjbw6FAslmjwBR30/HZ0hPGsxCZuKOtM41kIPoLMqbs8qRtlfvoosUjDieHSsW5ZEfpLwTRQ7IkxRpl8spMk+k2KpHltmBV+eGHBU2FEMKuQDfSKoUPDrHtxXBbrEe/K/3o9kmah4YKHgLKeWQTJ7Cn6htJxUvCwXVdXTOhY8YViDL7H6GJgIYKMs/ZnYdaITnWR2qbhDwPrtC4e6WmWHcbDUhSllDBcdQiOS9TbjtAlDEc9GWwo17INXLZ+NtBkT21yEz6gW1JPLI3y54GgF0RKjWLF/rHo5cRVmQ6wGyT2MeV1YNj+LoCOZFDDsFr1I3SThqRz68eyzwZw8eZhDH/ChHebNdRzDMf+4Tm4Ss2Ohh8uzHhKkwmGo9IBeuvIIu56HfGL5+sq3bRDITF/cC6jiU7GfMzHVZdENGm4RAugtUtFn4YL4BM6VD4Jf7v6iAVepaRIYFgBxggc6EQE4+NUzG5oaoHV7vLnV2qyx0GPpTquUSuhU8QZtu9z6RtAh7rwsJlZcWUKhB453jDOU4l8MBK/t0LyrTyV9oib8jpguGMEw/VHugD0kuwtriTHsY7d0XAAZT2MKI/d5sAJXSIJ0PgYUBStjRvALvERh+LBXmxG35YmoGInnCP+7xvKlTL2aRouaExou0PSUr34KNwt2R6Chn8sLBSKP9PwO9ulXEnQHytLqTx07fC+LmNC/l7x2FLMqtfWXA2KXKkm+LJG2N9A69quaPiN5bahTqz3V2fYQLdqRGj43eJy71Py6NpG0YBSai+u2rP42UD7nIL25U+Jl8J98V5Hb46WBygZonFVGK5KaZD3qb5BrP3x57TQAourrmqLb0d0gROxdqeG9xt6UrcQRv94rJNhAoZx/LrOgH4w2kLS7wO65DPBmI6CHHHhoiFN6563b01yaPmlAmWE0lyWHMDMos3lcoMB3lKupLX87lJj/U/JMwzGj6h3P5LWpGU5pQHOoqaKEd6+3tuov2+DNfEvZlQgd7aeYs9HH7SqZe75yxHd6ynOFchbpWEEy/abHqHkpuxzWCb+yUZoovjTmo4UHWD4man+Nt6NGAL52yCK1ke2oCw1AZL11Esn8tTfvmInu0k9kU0yA1SAKz4oRIWfnTdwl62HDfCt4pHS8l43l9uIqf9E77JnV41A9vmbienbh6aYtUmiNS33fRkPXJldvh/rCCFSJwvLZw0ocSSXPyzv+FF+bY9fDTjLZg9wy1aUtFxGXOCTUnSMPfspT1nTfMCW8afXe2MPY6WBmfT5uuyShDKt5eYFzkBi2dCqHwsUFt2WXxnWU5mSSEyKTN6TbeIXyYppLj2pOpvtUxXgLiYJreOP+YBkRDusr6ebN/n/KSxtwdizfhX0RvGnN2YKak66ddrXbWB5SqY3gwMfg42SJboNno3fURzyAVTiH5ajlYzI2p8idTx8jo8NkTNJSystHx8kJMWgyML5mHcM3O8U6Sv1ydInEuMnJcnY6sK/tEa2ptT34Cs+e4wFckhkgdb8eg995ZLSKObyAR6KN4f1lZJmj7GpK7NRt59NgIi9GNbHyGxjZ2cpMr7cMWiSG6/iszeETesj6YThbu4SwF7FRe3dBTQJXEmwtQ14AMRqwHvrcaB3wCQrstTSX3GLzK6muAb422Sdcv1mXgHYdqoqHhcYmWxmEMOOPateUQmgrhZL/H1SbCZbbCVF1ioBAZiK9TP7E7yB0f4x1BUckZBAvUH8dTmg+bNS92mV81QVn5QSaKLbludOOcmwjXWOjTjs11gpaI3TgSNEALhUgrB2caFaAE/qM/jS/PkD507MnmwS/fcn4Q4eRKEskH6htJhhaPnJibehMO599+GZEeqShrk9ZxOoU+6Z+9mybEZVrSJCxTndAN4Y89QZd8v3pHr3lYp3e/rbRKmu9nabhgKwi9d12dzFArMYj/0A7Xu+bGpXIlLgZzlOe3kmKsOlqmYcxrKHc3a5//tTU/e260x2qttUZhxDsszwKFz6uGQNwmr4DR+vktSSmYVW68mFIW4qPkHi1jObRtzZufseW8o7o6FjNiS9/dn1brI4J7ta9msFpAAlh0CcMdNWgrjkq7BFsPPtCM3nYGjQRQ4mRVA1zNgsw/lUhM5s282KfH8DKxMoMI7zIwjFKTVGJwwXdSV0pxoqDBdMnkGZE+2V3Dk7O0iZu8mum0+NyUkJ1iQ2f9QVETqXmM17Hr+UV+ax4/2fbsWWAMWxM6LCpOD3V7qduFF+hViL34opxKqjCA69HyMfLyeJfXM73d4Zmq3rl9jnouMB3flM67gD76S66ortiYb/+o0dYoKtxyTde83BzqNYSsi12k/KLuUS7oThBxSjlrF20nBJX0KvYvM0zuuAAFytIn7ScKUahLaVMrDtfVAjLqX2G1cLu4S3mtFVGh9vvp6a0GPLHwKqPHej2pOdJI1x5oCSfulvoO2p7wTjKXQRuBv7cYs+e28cSWPxmjA959uHYgWXlGrZ48k/eD/ZXY+9gd/bUutX5DaqZ/ilGWc7ye8wbfKMihG3o8lzGB9DE96RNILH6Y61EtATBxIY1/iZUeYpSd2ynllL4Ni1ID73qpZoPqPjYqyaMOqz2BA4qkPGgzOr4T8P2Q0Jvc/6FeKW6q0b8wp+UB4SsAiFE+t4vpPNGeWfRpdGM33hfsRhrLEmyfqJDWe7pAQPK6dK6FVrAy60fuPqpabqb/FkIUKHqiRoPEPBMzjJMR/ISfZ7IYb7VT3qh4wxYwVl/ULPx9m+/Ur0YlHw04OULvVCYK8vfwO9qmygcwd579v0ehPXq8UNian0bILpfnrXLDHeH64/ZQb0kfqxEi1TkstH0OO444COcVOcYJZnDzbitsLHND5+/TcMAcOGLRmrgRMYjw/DRwb67JL8pdSno6dOVkvXmWXTtm0QoTfH3rqqsH48/i5K2vWdxJ8H7mS/TRjnWYgL3K15PSZqHC7VizurGszv3iEdRhre92VT+LzkrmYzGFT3iULtUqzSVEBFhicJ369Ko6abRsOl+gk9ij/ReLa7mdGaJJxEGMvR1gnNfh0whh+a7LaaXVnhMNj1A7Nd5w1y3fxhaoxIpRK61LDi8UwskxbBfDezIvMH1cCVTGT/7Jjl4XPTcHwwQqvCjTS8L022sjq0MvTpg55zpRI3O1bY/Zi61rEf0/Ce1WBPUWlh3+6IrpN0eXGraTwbixKXxBEYy9F8CJ0KltN4KgQEbsXN0Xi2nJw/8dljJm0v70ZoV+cPGAqJvy45dSymCJzjPzDavEQBhbF98Jz9eyMINNjtyX8hfBcJy7P4+73WsVQ2hjD77vrJieEzw7fBSx8uGwMoxaNUKlBtTpzQjELReCY1JwWvVZcPo7ucPKHZqnmyf5KdSaxPuFmoMEzkavbgN0Qc3+qZB1Snaxo+x8HQd+xDMJqP8kxqccRVR6vGA57k1cfrXF5KidAqnRcYb/YGcV2BFRo+qD+5EEfOgQnaj1+/arA81/04vU68xng7k8lZO0NY1x2/y7JuHyjmmSOvequZyvMMVbvAsMWjzLgM0cknOx2+HZtJal5MuptVkY9kSqkpdwt31QeiVskmKzSMD0TKm4SZyz2OyMaEj3TpaUxXzB65IYlnsVreB9cWE7Up77J9dIk7R6wiNJywAKFLT8MqLX+cocz0lYg0fIy3N4DB3jKVtdpHLqtjCEWZet9WG3iGLnU2u77Nr7cLm2s2sZ7XuCNrwOOOZ2fX66+km1LZ61e54nHJOcUepYioI/4Qiu1Ll1yWp0ToFod6fRTmMelXUjuabeb896SsVlTSMMLnR8lhZxZCKRr5dhxWdNAM3OckIX05Lnnr+nhTt4nSR8PHOxh8L7rqKP7gh7PU0MS/UUXmUpClSBuNhr8BCpGrQKUsW5VK6LkxAHbxdfiT9T5qmbfZfNR+KqqE6KoYqM8aZ+CoQcQrbYYJ3u7D7inuTMNMJgxhkfc3Gye9l/BoPxGlLjCOyQ+PU397ijcTeWWjz/iMbJ3pJKqYvm5FZT70id6jGP+sMgca3rvY1DoV1JcDEQqvSr+Oy9qZycy0ngmGn0abK07k5BcPH+9nylFOQyUUD9xOagtVqvzRnALVsX7A6CaWvfdR5SfuTxynB+4uOSk4Q20Tdd7sYRQj6GZfhxfu7mQO3P0Usp8UzFIpN4zlz4+HdEPJiFdRXR6XrCk1fGp+9PclJTwdjd/dfDht6uRIFbgn35y4JflsGj4RE33ho4yIvdneU/uMrf3+jD0NpeNEKXQJBbBrHAT2PP4tNxr+mMGKo9gbafiIwVm96mlWb8t87t0kR8T1qpqn3hESLmE4MQCyRbYk12AccxRji/uYADR82uBQvyfu8q7mpOeCglLC56DhF5Zzw8UlNByjJw2lLPH1YIynhCdwv/nDS5nh99RmBdKVDvywKhmEUr4soBlUel3ylvzpW/2x9rKZjgp2xjYpeSwmOs/QMGFOdrv6rRXqz7aDgdOYvREUe+Mio1GiSihIYuZRftOBNAwdCpNGS9nltux5PwM+TXwbFsx+cImqQmE0/Pgl7ShGGg2nOkDiUVEEHoZVmQuOkqLpMKpj4RK6FRmAMX2Yk9U+qlPjZmpeKradmJPMarlZsZmyL6GPf1wlFaEp2c6FwUT0L5zkcDxZKuGPKvBYJB1CwyxGgPSeBRglG2O9kdIRoLVNeptlGqMmOWxV80DMsym8SWv5z85iqLuy0mnZAmmCe9upRAjrg61T+lBqjpYVkwvw+ge86gcThwL7v/VLxXLvFjnKo7lw34qMlySJ6vMDrB+Otn9Uad6oKUeL52QzPNcPRUcVFLIHxEVR1d8WO/5J4QKqadCdT5ds0dlZKfjmcsGLk1vLXBIN/3451mRJPJEava89hbgrQi+rjFzYaIXIfxbi1OFCLIQ2UU5p3NeEXNK/T8XEtzrVIk9fgelg95vrYTVX6U0bzWlQEHpaCh9muNZA2cojoFfE68ev81gZc0UKlG/cb/lTpyrrGwdPUb87VN3wws0UjA3O1mtzJi61FmEoOv/AYS3RV9nhybtXs5MsBMP24yL01iLotaWmgJ7ZRdSE4ZQXCb0iVMHYTh9ysb26LgZju4ZIhGZvy8rWMO9Jy+Rbyvr5Vg+EqqwnuqCvl6e1KI/XJBEf/BV3SbYBE2eJTb7ss5OxEys9DFuQC+gu2ktgHFc/TWhTaIaG4+gCyokTbJuDd2W/fmcBZuS/GYLyUAbUgnPAheH9UnvtOtnDmI4PReip4pDU057x9kV9vpE9u+t8hkeJG1GYCgNXe09Oss50i1gSnkSCFeSSLULKmc9QQGye6sLABdMsHh0n3XDAabiQHKCUqFLlzj2OYL5I7FD8slOl0Lyds6UTxvzXU9ZjUU9PKVQaLlWFnZ7Mt0giw3BH7cXm1JKTYrtqP4Hgq+hiNFxNJ6E3CltoTCcZQt9lq98a9fvN4+PDDDk5cN2eDi5xW+W0ZCU8AwLE3aaCJIqSG9+KXS7FCGhW0JjQLh+chh9HdJjGb/reL3F8HjE3Nkn7HjrVPHjw8POeaOxMKHG+QyG/N47E/8AxX2XeJQ744dexe/ST7Ujc0IIB4zh6B3zQkio/85eu8/dLsoTvKiF/m3F+qXQSPiNrfc0ySVaJsrz12ureRWU91Vtyg/YrKsaD2vrBuM9M52K2+irDjVt8lskRdyTwQcNFqQi92dx4XNsjAVAMGknnsbrO/PrKTnCT2ab3MJs4MMew4InPcVR05JjKLpfrKPyEdjXepeF4FYRukfvmPtV4rfMkVxLGcOWThC7V7oRknvmS2HCqpP1qexbkENdr5rb7doKSiynolh2Vr+0fAig5H5L2624HXzhxDYn1zetdx9VwOol0XDOZnsVKRmVwYEy/oVDRrwraqz9A4i7ViYQtAB1TeTFXq2Z3KxQ43zfKzimZCH2rvgO3e8t2w707ouoKhUBlN48XPcWJuGCuK2M45zPqSFw2wqFhQgBMK6rXKgw/16g4uHTJe1wNGKA1SiaYVlxvIjlwcOuU/8SeajbnzVRcE85GfwjdcYCm8e55tyg0qKgBjOO6rK5o76s2u1jm3NOslB3Zq0ha4YUb2lP2YurD/jSXwrjLda9rHLDY2Lfq8+zangWHi23LshPzb+c6F35R6yPGYZZ5oLuVH6DhqOuEZk6BxpOhuyK7piQJ/AIzfrH07VihaTx7MhKXvieM46LmhB61joJhu7uuEBe8Cj2xJsBDm7gQMN6tMIg7WjaoRvjx69jrw7GDcVypG6E9hI/DeOYNgSPjMLJDo32cUw6VqpXnG8UfdoGQhDkNHxU5c8mbp+G3VDijtauKezdHcVpM8nVlsla3amWEzp7dhqbtQUjoyVbJFDzxN8DlWlKEZX1clcpNgnbJfTw+FSXPu3DXOCnYdaXGQsMfv6IiLF4++16+lxAy+pRuPNfWmwF6M+B5bqZkH5ekTF28S1aFmlivmgRGpnP4TQj7mejbNFymc1F0UfsLDL3Uv//6LRlNvBS3ej/NJclWWoZz+pl52QhCWobwpd4PfvvU3oM12TLaCM1yVkbPvStF5zHyKtG54wN61f6LhiPqLXallsgQCxGeieOIx+ufb7BE7SXVgiv0BqtxI3Fn0rm9Ifz6vuRWG1R3mtzqT1EinOYqePY/fVLJzjDfZsc5II6n7IXugHBzwv3/qDYH8GgT2KW7r7JJ3ZLnOLr70ps8ImkGr+ooIZtpGelelOnSqzuUzVLXqxb/3JWaphIvGDbCQehQjxNsA9Md/gidRxp6dPvsQ1VWG8VVZ3n3G9wssNZ8bewPZC/ZOqNkhPZptSoJ3Wr3R8OVfAA6igT8aLgAD6C3Sm+QhvNTNtWNRBWAsV3SckfZWnb7THnbv7+pzrKxyEau9vFMLP87CmrO4mdSj3Z0hMJwy/v+GdSrjnKSMqwE6mb1hR4fxsfjs6hhqKwA/5EdqZNnWsVxqqXkEnpKvNTJugL7VeeoojXAsLmezZjHypBKv84J4MIDrJjj2yqhb2oGJX+ZPqV9WYu9AYOUDMOPARwv1R+Ghku4bKpvK7gAwx6PNl1Pdfk6rFN7uVWbkkAKgdJwvuqWXm/sSZ1aDh66RAS/jN/awco2EPJFWGtqvuqJHcwqhp3YuTSbbS3Rida9kfOY++nYACVNb/ydz4JaoLKwjc6F/9FTsyWQVXEnULTiHm6CAZI5pgyGHeaH3W2WSussD/iwqi0OTGOpjP7vj0x+VWQFtiS5/46a48aWMWd5ukVAnQi9/vB/3r+4SpCJ+ffJngSqizO5lC55oZZKj1giZ0ccJnyMTcz3J6UJqCNh9HXeIiCHDkv4sfjrctqHxOpwgbYXPTzkDsvD2TaUdRh8EIsWH+v9tU5VIu5U2+scwJY8ybads0+g2OcnSmOev7sVv8Ex0G1Wh6rukhOrze3/h1TGozPGesZIzk/0446Fp7ntDMAsS8Wa6/RgDt09tbuqqbDloG1k29RUNTPQLBmiLOkzmHHIOVF1CwzbfebQ6+zirGEpd4w5QusSb4MHVjtw2fRLriTcnvpeL/HPOrTUiFL4S86aBJhpvfPzP6S6aDz5TsDN9iutlQW670tSqCAuSe/Ef0/6UfHy4XK48BCgK3vH0XDHQEKvgrXYeKtZgepOqXkazuElFAcNQft0UkCEwnURdBzXiZrQGR8zDHcuC2h2yd1z+t0NiPt7Vdt3gNDbj6B3PpNywLEniDTATnOFZYReyZ3Q+Himk7mCyh65/qXy38Xuaccd+AjtSrLCeBM4iBtqCPePxJi55ErRwWtyl8Qd1QtUknntm4fXPpskuPpyCt2EHu2nraTc6N9/nXJasbOErtYrMEfcVPAYxnD+MKF3pATXHc9U3wnVqy1Nq277PQGKBXGlXFV11fiHIkxammn4vavNpjISGq6+itCrki0YzeV0AF1FeqM0no0FiDsqcofRn7KtxKlGgtSv8ixvOvxnkfZpODbOId1Lus0w1sc7Ys10iFbxdGN+/Qxl7mi4+npCT5USFReID2gE5UoYzzTRYffYGs55kwqzuyQF/+K13zk/5tDdVV8ShvdeO3tIiMvWrksDHKoxiXIM4zo6LKA96wNhtGd6MHDiTvbQWPKXXJp0vWfxyOOSo6i0gMZTfoK4Lq2T/tst6oGbXcG3zorw93kBh9gp7hk85Kd4M3FXQev+m8d8HRiLov+dXTzs5+47GVAw3p1UiJtDJ98dx313SRy3xJpkVxt/aiw9hCDD8EfWUbZ4ozCcq8J+c+K8UanLrm/UapXED+aR6zRM6FFOjIb35gcdJN3Atf2tAaUMYZDk2te0ZPfimJY0Pl5q7zoB0vB+xeipJhF9pu20xEiXNEWU2tp1YaidHaFtOd5jQBVoouGDG5RQTmj/OCgMauZKZem8a86Iy5bULO9woieH8kYpRkVH1L+p2ZRAHNSveq8ipCeK84ljwFNNOXCKy9NwORhCU1qIvaG/7vKK4zZII3vvMqwtaQrYeMEuQrNqebDFjnntayv1RaObIBCZHfHF95ruentnk+O935IwwOExNdpPsQVEhDa5MdG9xC9MTEbHOz+72l/HvcULh/GxLrBwUARNfHG/LtyMMY3r+0ecH3a7iLcNY7kSgRPNmpvonFta7I/QWi2/LZuzLeQLt9TSavLEaV/njO4hhLYy/ZbAg7Z6S2NTd4WthGZGEcZ9comIOzsveY4Pm/DIHtEuiis9K4sCt67yGri2eUcjOVtzZPDk/dODXmRAsdSbnx5LgTmKtftxNPEOm2KprZnA7MSaJkkpuDQmBsMq8yES6+hPFTPizpXqFZ7DdYYg9CqBwjpRVysL6Gpiu9Dw3jYjWWp8za7ndlsBQvEnGi6XQeiR3i+M7iYQmw4rkZSqb88Y9s222/c+tXFPNLsOhwqvqHqnmEzTq7j4tQqtjI2XEYODhhkc1DRZqfzUfaBglSlGLIz+FEAHjjyv+OmWAc33JRs++hb0PhVGiNvqEUfDZc8BhRMpaiwMn/CJrnJxo2PMZ5OJEx1ElEJQKxF3SbZfiRvFkmDcGPyzgkI0jCNBJSMJCcF4cmOYvpiKZdDwAcQV6u0B3dMsgmsdlbHR8HFWTBgVQ9Dwi9Y6Q1EkGJLZeyVQxspLjo+E18JiXXXJ9RE3X0yWSu4oKw5fiZkhJxt+glWuJXSrCzkM2waOUDxz8E5ZofFeYXbN5q40nHwSoVWygvujrPaE0NERFLuAeXa1Sg/cfjZBJm4pxMiuEGZb2U0SlTSuPwbtdiWttFtynd5QVrrFa+/tXbAD3JhStoOxnKwBoVvnZRjTZe1GSk7T8EEc8of0QKu+BYNPiBFJoodOl8GxMCveOV7mxwtiqWTcJQzvlFHsJ2btJufVPPg5yvvQ8KdUXK2JlAzDxCj4IsVQZDTh7Wkd7PNS6cGEfJIjmbBMvVKuR8aHwXdT+p6GD0IelhYK2qzmAKFdbWcoUuST7/Q1xEnFh3wSTU9oDlVpDtW3KBNxW4KYNNz1cDpS2/Zx+kdOd0b/UvJAykeuh0y+mUpGVm8toDr5RQcq/45m/23HTsf9/UxzqXsrDR//ZAOALnL1ts2wD9nPkvs73Pb9VUmSX4Ief04kUVriQ9jYfCyfn2mJ3lxsn1NC2bs8oNXWohIa/i2h01baAEpZroCyq4hdOw9VBIOyDcMvs+cu5czPTaHox1dlsEO86Xue9Q8nmMuxNMC4jldFaFWIBUZ7FhMSN7SnsLuFEyYgdJXkQ2/bQfNGY8XhGH335zexzrpve61RpIWOv09Sy4XTqFjZmjbWf1kwI6m9vR2/5HIzkRjhGc9ipctFtWcBx3x94PvDjyVC2HSnhPtzkyt057um6FIRSJTvU1zZxo126fG7WCrt79LZF2eXrry9Zi13pnjNXU8i6A0WSDbMbd3N6Rt9PdXxqeF08toaL6kT6jMNo7qpR2gXtRbGdEI/hKa4IIzr32cluUE3sK2C3iW/QpwzGMvtPoSqdWoY7mBKKLbISIrzkORf6jzyl2EoTWigGm9hPL0i4NhiInAwXOj8ssmYmHQwlqOrXqmYxJuC4YKEgN6agifXL/6ERuPW6CJmUxKEHhX/0Hj2Z7hsBya9cBqO+0VoHQmt72Azce0ok1zauwiHuKFtCcZqrx2CuKMC0FbsstVYeCxCQBuOCELolAYmjWd4BTj665EYbmu6WBmhW+E8Gk9PD7ienQFoOJLfDQb9FR1hW1mFSwZ9xDDDeNb/EHclWkPD+VqAUjEoMthc3+3EaBSgjmeSuLiD/ooG0fDrQqP/krIx00921skq3cxu9fY78ZyijHO570JC7uVbVUqdtCq/7bfcMJk+f1JwiBt6oz26PxtcNnCn8aRZXnYwSmUbjOFnadqNjkPZ8uhsd/Aj9I685LUHK0BH9leAsZ4iM1diNFFapJCQuyQ27KV6DOzc/p1zEsWvz1Q1f0OxwDfl8LcVBgOUIQyl8fubBk3cqnE6h9HM5s5qEN0lTwvvaYlVTRoINNyxgtAqUT4YlhNKaFPb+c5Itn9wOAlV0GFVMW+QDeLoRbLBNt8d5wOJKd0kUv4dN5juitxkKW8hk8DdIaeZxYnuFgeJ2WIuiI/6umStUU5DY1ocXkqk/MhENY/SMkvBrkfPsxFxS8ILNJ5nI+B6Fb0bRnMkf0JTro2GWdYGyT5JVWiu8gJQPK068oy6n/W5xDVxboaKlN64I+kDGv5AQ19c+jtweJZ5kbOKMM9eSO6QT+hvcyfsJY56ElBVOfDxn+G8S7Ehqe/zYxoHZpCrFp8bq4CrnSF0y3Wh4Wc3y3d3CgVV48PMX/0BGNVRKgndSvPReGY5iTuKCjLE4r3bWXOEMyHtt1EqEEmwJ7rlvn+dxXhxl80oKxB31Y9j/radfuJUA075+2ck/FLCSGLONPzxa2Jf0E/zTOWfmmtFXJUd0vy7HNkwcI7bnR7xVZ1O3ABGupm7+Mo7RiTZUMbVmNjmYjFnzvQ6XJ7LaDgu9GX+VfJvk40KzC3u1ePOaDyJqcQdlUYyRmhmIwahJIJomL2bEnrKz4cMvn0UTPAqbaRhOQyAXviIkkdqw+/J/DQa59fLzl1miY9kj2B8QW+RSlC53R8qVtap0NjP9EfgxJJaJHfbj75YUxAZPAqcmpf6g70iYmhnVzeO2MU+ywTgRTiKEeuiRYmp7KFhZhqrI6QnXNlS1bxO1hzslhKkNtTI0310EwjDhVl+WMwS2ygNR6XAIY4NM4iE4VYkAsTTouEy8D9tJYCGOyGGbqGobyyXNMsRHYj7S0+07b7IT9NyBcOe+cjpUlaDhosbs22ZKmgmB51H4suIbrKteAxVEHSWoeEiMdEVSjoIfXW3/bKHj3ZIGm7TYGJZySQYx5UeMgk84y3RcK7Hz2afzsi0dt+JkB1vxMwIPTo34yjNEVkyGi4D8RPHI0nhrOVW0B+GlrL5RK8uJEOlfzXT4LHBNUf6YfBX2hyTVFKLzI4XNFzN/g9VhMMjZfTR3id+efcMVJeMxb6x1A6JMh5azkMM8fhUzi6MY3ksGX2SnKdbZe+3copGbLey/NRel4kJBUJpuezED3dZ0XNpbb/qV1JfE7s+3lmdOAbHIg3ruALBH2oKz9T7huUiIBGFvz3j8av61Z9yswpyw9pObOSHPXeGshG0/HsYDL1oU1u1+fudOE3GCkR9wuqoDz/BHo03FdaT4sTyRJ2xo1Cx2uWgkvWQ+yqlGezNUkQqPE5afsuq+8yeWMrc2MF7WAMZEwiWLZf8YeGBzjm0usv9MSXQVD9VY+ewA/JSx0rlfcy7WlcEbqIYMLRsdTaLCps4kGE56hEzCJnBojWd+EMgFJ6iZcVhiejy5mEN17ujhfrDMUtYC11qhQ5dH7rG8FVTqKm/4qoErdhi8Ngmyd8YS8hWzNVkcRt5+nJAluOrN54BRR3u13zqRt6uVBPmMn5Cg+OuxnQr1XOeuFStxt9Xe4VGyl+THoJT9WjwH9RdD39NNTJwQzWWzOa6l7ynQkp7OW5EI6NqScppvY76AO0pIYYkfr0udoqaWJzilNca2T1LCfBtohuNCivhhjHH517eudnz7Lqmee2HMrf8Pfw1lK/GvV8KmNx/X+UchOVplJnwV10fYdRpDxh5lU8YhRVjV+LJwL2W2jNtUUnEf68WRGY/BBqG9wokvB71Khml22FPH/8KiZ+39zmC8RkHwmZO+I1qATrdMfJspHBbpLvln8F4sScIm2JPsc2q8UhaJMUz576b6bAZSFGD6kzd/SdyVdGXadgZU+mMxxBil7n346z96y3sYyQ/GjUKckxSm8k+zl6K01TWIr1/eu/kWezs1ve84KXGqXbSauc/A5FH+7NljhCZdD12AzEn28b8umopYKxXpyjChvxwGP1F321Rdx/zBY9U7KiAr6MgDozz6noIGH5PSfaWjWyeF2w1ep3RWObwSWRXMIoVwCYrS+T+veZ25bNAAqWkcI8l7fU48AeGYN1VxBKZjaDbL/PyiWTHFeXY6zWcdiCXCqRpzJeSMWFbKxUM10eq/f+L81+x/sZEuSYXDwKm0gG+EHNuyoK3p7QKYC0rA8hoe3XDbUwW6wxAwy7O2KzUE6qzvsK6dGy9IOR9Vlw1ZopvOOad/Q3c5+NqHO8ExrPDLmAMocabWSnt/YBhQ4rbi4oV97skouqCsxqOfyBHS3Eyd+xr0WIlAhY0jJgHkXfmfd5tTkZA7qpoI4xjmL1E9p7yaP2p+NqogKiDI41XGR7d8iYyJwxX/xFevni6NF7EIsJmjfAZDKe3ReTeUgu4qSL7uOBRXTsFZO3qhDEhTsRgYMwj20pFx+a9KWpTL+XH9zUBeyDh56nalizP52wdVeL2NJxCJJFLZV007JscOFUPFfbvp1hPwFQdDuOY8D+R56ZSwLkmXA4kVrJwD2BMe3Aa3P7immRqubkQ3XviPlkjb69JfzAy1eR12ZfJpJ2q6e8wcQceLJs6ANCwp7Lxq45H4yUCQ9jc4i+sd+PARum/ktXfpZlAOZFVRY807FGFLZR7VpQ7AUci71DRPQxD32uRT5cyg3KMj8cJ9duI5pdU0nievEtqKLGW/0VBAaxOiTbRsAdD1kZE6wYapm6VyKOY3GQG6flpojuPLniHYQ0CCV9BSGr52ZtsWw872bjXRzB6DZ9wkj3yvknOBdVn92VPAbMvsYOpw2Bd8dm3SCgwro0UYO/Mr8PKRPu5/z9F2sO6fOwylNc8PtgyZ7a2Yzdauw4wuaJWR1NiygaZgmY0rMM5mdhsQj4ztYRJITEMk2FqTJVlAyEYPmq1WPVXsprbvsw1JDNNt8AGBlniImFibFTWEYpOS/HaWZX0Hpk4Qy8VfVdlpB6wJiYNjPbq60fYUK9fGMN6X5PH4rg9OPh2TZusDYyRBsOP3pOn13ms1guRa2ikscTWvvCTxcJskGiSqY2l61tUBxivoq72s1j6GnHFKsXqd5QSZ+wrksFdPp7Zsg/EapkDeyOP6mtoWOdh9aYyS7ZkepFGCOsiNpCKYnrhETmWOiFhQ7ZfnI3wVKBNd98GfOmRC7mbSaMSeXre5xkvvmljU6kScTkYTlySyFWyxj5X7McFlxYBOvwmcQ4klh4xVRj4sp+GspuqxX83LWosg9eWFIXx9uWsI8k+MhxMBo6R85FPzaa5bjpQTieOQjCcQEWLLgfSD4dhnbpFccrgAbCz1dOpWzxqx3SAYX1UVrapiDqG+OuCu5xTsr792k1546ARJzsSEV616ITldkPj1WgesNZ0WqHxPoXtfrKwHYaNFWMHFL+UTU1f4nOEDem6whgv/QhmKsaVmMC0SttMQzTFvTcTvO/nPSEVR1ZE74bsDeQdmgIwnKgvkVeintGeyuYiSlXQmzQ4ewRj2x2VxZb2bBlN2JYM0imn2ygfADt/+rgsIpFZvMXFzE6rU4v6QLKy0caT4WZ3EUfgn9nDLBPDcXinYXiWgbxFv76vjZnAk5MM52EJgr1PHPm6kMuRz1rUnsc4Z/c9n/hqSVuhYYcc2y+ry0A7x/rGp6WYLgzHRm2sfZeUH4xhU6+cGTORPhaEqaP26TQMk4DIkV22+nTyhERmuzQY13pWeJniclGH6iWDAhhjQHGTMHwmcWRwMrao59LBTT12Txov7mrA1HcCxrPtHdOXS3fF2Ner2oWwaOdF2PHnRBxC5KjwNPJiHRPGxiMBy3Pl+4Jd0elDv+q5RB92cA5VBBj+E++ummoaNu9G9klsRpgFw3B7GsvrldA5J/O3b+SW1tmhzI79dbhnsafD2C/V3kgs63QMwzs/lLOuKsffH+vkPQpkUQDLrlQsw98qnq9OzDGQKliOvsr+mk2NMmh8IFPAlHkCu6ow75d59XJt9vbCldQTtep6NwHJHHe0EGBWz60/9AubaIhLOi1//ZRMhItZiCOlPVQyEiu2Iox3+B3/OvN3zzV1xY0F+grUs7z4fexlzfERS7K6pnlENmlEBBnIzQjKyuVPjy/klDIFjVd9LWFLIR06EIbySCQmdggJsCe4fz9XDXNhqFr4icQhVi3mFjO0FjkVgYGx3iFHls7p/ay7jYQ2kPChNSp2slzeyKCyEYlZ65HZyxKGJ2pdalHGfe69bIrkYl2N6PfdtsK0UeBhxSZyzxj2lHrPUh4KhtMkJ3KrnoxlntajvlFPRuQt0+4pEQCPRYMui31LcM7j01yqSFhiTClVDM2w7EAGoknHklY3fNzADgkwkWu830m0yt8XrwLWfMk/B7ArAUpr2jlcC3vD6tfb6XbDooialADDsud1Bpt0oqe1PZ8GZzgpx9NybedacKEloUPLtbYI7Oy/2LleDXIDeOS60lqeA1PWlGAirfVBCsNRXBSpwrSeJbgUCunpHnYq4Dxult5HXnQ7ei+xcPtUYFOkNGaxv61tyrlfXwyrqeiy5bd56hPL6SKKMSeDzfoQoXo/8tibPboSIQ+G1rIhLiDaTc47LLsWs5tkdgThaDDV6YFNwjKtY10ztqmUIkINkr6/B8ZoS2KdrEpgyd0Wtrqqn8A2Be7CMmsNeflxEKE136wn/qRaOcRteA5XrUdRHVpOO1DYW36x1xMRMVkUd6N1PkYjFeV+9YLaS9AugFOPQ+uDvMczhsh2Qcn0wwDfSr2eaNnzPAsYbg5FrOftTSsNHSLdbM+21C9gqv3Rau8QG/9ZEbuwLJeWdSQSAaW1bZAAG2fVOSusN+uuRoG/7nSEGLO96BCrNcpCP7DsM6GbXbN9YPdp6uQDy3WUI/aUms3GTqp3P7H0q7Usw/JnlRoa7FlNeZqRqCSWTFtdl4237LJBQnOElWhN63TWKESKb0HLf2D2+5IkE+Nr78wn/nlc7Qsst/YEYiqXT9UAsS7LjkZ+U62HtPxajwPjzZcwjtOUIVbi1CUsw3/DEtCUjKS1bMaptlBKFnYMMx3auuocSGu/GmUSyFJWXRHHk1cBOYFsIKFnh/XxUdnpWBeF9Q77cFPJ6ltahiOMoZEFN411L3Yv4BzML4rjXH9GsbBI7quSrh69ytxFsQ0o6U+rv0QGBFR/bVrHRvIrx36slbSu96Y7H3wIex2dGuv5zP585Cn4i8It11IMa1k6ZyU1NIsCYNkDFdzYKc1WWk6xKLBr5VcYa3sCOMuJ1CoO1vRkemxdQwtGZz2Qv4dJkTVhrysLJXY1cRtoGbIRR54C27Rc0+3AdtGDaC2bNCBCcY9KmXcbla7quSrsGv4MFu0e8n7PtezjisnSU54Qq8FLAjOAUwrztM7HEKe8jB4MltHnC+zpWbqJOWRj/UBgbumLRZjVYi91dYoKWrbp0x4VLb/NAFnSYvyt0aoEcisJcm/6N10XCX3ROsaPHkwDqUamZfbuAWTLL5WishXnR93NznMt86q+SmZQ8U/PPlZ/s7Hxz3drL6ZlNA6IpdZJfChafo8ZLIZNbB0vkZ8ANmW3aI13Nhn/vLK35phZLPoC7tSGpOVdBkqmaYmnwoMRgwjsvYllb9H3YQMDM6UoaPmleOyjVBKtbfMgQFzJVdFqL8kvAs9Qkiusd4KK/6weB7S232LhKdR8rWziaB4fs1i7Fqzj1wk4QUNVskOdGS0WztIQNgMATyzODUpK0pqWcQXEblnXhSP9uwqSVatNp83J5dJ+K4ow6ltRSdTyUSqj+Vp/Mq7/vAESBnRRiq37p4JznwKxLFp+O3kTy4NG4GSpzntUTbLyJA4bMov213F06booywXNO50lW8ayfMTyJcgO7nKvYfny1zpXZrphtad8F4HSQSlR3jffnK5KZQptPbT8vj6Z5tdTnezc8sZSlkTXvWwS77CrZC00rf5RWUiNYtUM0ruw05BlijqPLJZe2WVwsaIr3iwsz7SqFLOSL0Sar5+y8NZESw/LH2Gj7Ev30Gc3Y5YkwLyBvlxrnMBuNZemdV96nwE8Pe+0vzuVBPBqmNJaJpBDryKCAWF9vKc5lKlidWAzE3vNpUx0WG9+GBUoJD4G6053mySQhldHy2xAi/nLFH3OAvhXXevvmg7r+hMDSQCqBYXVzG2yV2h24Q4vxV2UsUB9S1o+3rrrUaYoLD/yqaqlIOIOsYj3zeKfFPje1H22m8pupN4Ju5/94gns5aZgR6/lXcJR6fyvBO5iNSCw+N88CWLW+4IPIlY+FanhdjKTzaej897DqUwGNmsLYdHJsdgTvlcJ69q8Mh+rKdYGy+To8d2zPwet8xICDWBTlR+t69/sqTu1Qqie4gNXp55Unj8sl/VPFUXRgWVPo/eb7aEV4vykTi2RyH5xaL1HaWfrZIk112koOJ2dhuMExfrT91TqP6Q+RwnWdummzgoR1dDMp0gqQEeJbLYRchdbVSsIlfneixJwS1nuhePW+1MAB1DQmK8rXiFOvaLw10ya/rMZwi5B6TV0+c5eTUnBdRpuwF2FpfHX/u5p6nFHco673pn/g9Lm7o+tU4LjaKmt/Qc+Sbxn/H3FKzu5EXFTv1Wnz4vh0BFkqVtN8Jk4NUG6d9lBUHHE0DRjYxT3y0ywBuUCxjaiZT3SlYr28B7tNZkny4zhMIlTImfVroAzgYkfELl3pmCO4wcTiUVIOcjbTeFcIFdmK69rBNGZw1DXKxjdFNAS2UJoK1IZRnCLyK7MNg0TQSTyqCaBC/iLT0bYLSlkdothOfRoPHIzNNzMWaCHsIsS5v20V0U3YVccIBjbP/Voyi5wZBiCEZHJAYLhZw9ejqjDNOyiR+U4OdRjDz/eZml5Wi7DeOmBlCvL3cX/OkUHpcaWjKg38mZYD4YpZ+o6eMhdtR1iiIzCxvCAu93f6j9hJTLM7H3ukdluvk63TNP/0tfcK9KMBhnMQCLvx9c8faeT0q//RjjIpQTccJkIItnsOZD3mAxnp+Ka0po0DE+HyClpZlZemRMFkTeTvExeuWuy44kacFAyx40QrlixaMBwkvKBVP6pRQTcIqcqEmnYZ281kzU0Xqm1gCl8RRK5iTh0qtUoF9/axzYUzZbjpylS7147XBat1WyEa/IuRMKnC5UZeB32U2L5V99UhsUM2ZTIq8P7PwI3T2QvOmhTBt2cDImsOzVuqgoS/v7aWQMZL7P3j8fBnhq7au5aDjnElqJhqJlETq2c1N00hcREwtPX42RI5u+PM5b6atMwScRAKsTVmEy0A5geV3ydmQKLf//p2XY2xOnVZK2IHGI0wXiW1gdMdcs0DD8JyEVqHZEru+W9kV0ZThjLuhxULJWa0touE0nkVTyLKgT2eEViUkxDFv9Zt5AatrGqwFB/sL+/olN18GPW9FWUSNiscSRpVO2zKwbX/HiWW6pJEwCJ01AVclyTJSVySfetkY3ill+KG4dHFD1AnnO28xuHyE7t65XWJyzlZzvZkW5qd57bhcyG6k8kRk1wqek/WNcaACnTdW7R9hAfmZlA3vGeX52uUxziowOIu+BsR+pC0+ZkiAx9JCJ3fUVYApZxgaj+dxekOHu8n2X1p4n8vcllg4xEMg8WyDPtyZra3EsqSKWbiDmRkqwNw+4j7LwTM4uGKdwismeHG6a23VsaZYpiPYptsdapBCTZiFGPa1NO5FWMjIb1H0aUqRHZcHU3cynLp+41bftT0uACFEI2MKzLSu0exY5IE3XDeJDmEiJQHSuMGyGR2JIg0fz4RiN1vlhbbISTiGySKhiRALfIIaVRGta1xjYh3QcYy8iiEXlO7OODEqH2ifDE4Vzx2oayQ+QZ6lnESNsj+0bYFcM30tA+ClgV7qVhVyT6Q0diTH28eo0StsU1GRQhsM/C5Em8H8x3Iw8RocoaSwGMbjJuPVobSfkLxrFfnL0fJAWFE5odRTjySQALho2mDZ7L4tfP8GGTAXdD8lLXKrsTuVXPAsMVcfUfVvmrd05hXMAit04xcHVcFwgir6Tt2c/KkNSAzEgQjfFqckzYEnFiRprzDdsSVaEknr/D1rTz0rB+4+xDjsGU+JhBpkAXjacsEWCryP+Ese1SwFy5dLVWVhi+kVM9kUknN6kwIq+SEDCG/zQ4YSo6v4sr3yKyizZC9prd+iembOz4MM7b/5/MQcQrusPpzBI584tjoFmHBwC1JaNhz6TzJtOVa8F45AoJOwp50bBxAKym6j4Kw580F/VOQ0+H7Go3wdldQlIsZdz5vElmTuJgsiKI7C7I8oq4YG37nbJh/5eYpzTsMWrV7PxAw+aoGITfEkXaJtBKDokkYCoTGe6C7FAaN8l2SW6V5gyLe1s8jtpPw1YZ0mPqy3oaq03NLBp2pMER3ok82w4hRjrj+EaGhb9P0ucligSvwGbVRmTTShimuojIppYtMIapVyEy+zfgdFbtDkWtJSlhjbVeRJ+A3fzp3W3Ii31PhcTCZZp6EtmWhgcMU6XSQxFJGUB6JTZVSGHuGEi/8vwGKSI0jGujrOtkLSyNF2uLsKl7o9CTDQWv29RmbN328TLvkfAijGl3UjaPHELeYc9T7JgSrwiGP1Ns9nGPRGnkPxySWtqBZCTRjUxSW+L0wYI+I4gDZC9q8xO8DZunpTZwXLPv/uq63qM7RJdCk/oOvmBnTXWTOK45OZBU+o0LstvGc2CwCVWEsmG4NredfSdEithYfm1uaK+jNgN7pWzW3396ZzaKCe+3L4R/XQnDoHDzixnQmDWcNB55mjow03g1UGeOvYhAS8OOcABEmYYxXyKAhG0VJMFwfEwir5SLeYSwyyn8jxW7LQyfWzyYUV36RJQyet3kYXQ4JIda6nQ/YFNJkNNWffHVCbvKkdGwc+r88lBo2DXq/JZbHjb8dh/69FS4O79aaU/kqBLbpfFeSM/o4vvCWC+SPNkUJOeUaITybOFM2FIDVRovvh9gO7st0zDCLoFUTTyMbWNxmMqq6mTTQKOuQuQSAMZ+hwExojQMzkmP5e+UD7hx4XJcBnrct7slm8/SeL9D+OHq4xexOudKXXZlDlEMbAQ2qYFXqJwU2dV22FD1KlZ1GK5on8gmoUySC42SDpHZiPr27EH+9wen2xoiLGzrZ2kxoyq4AcPpPPaQ2jm65lov5cGASeXtju26gBG5lQVm8c/7DHK5AwRsFe+3U1BGzwKH2B4ZcNoTgw6GyRdc+KNLujNjvXNn+FdJg2E5dqRPIo9KxC4lYuzL2XCV4w53c0z6TuUX8ZvhG/hNkNIwXcj57F1E2E6tqLN9+uyejPjdW7r1EJiTT+T4Qp7Qb6bsSzFlAUTek1Iy99hjPq7Sdf6h5QP8FH1RBDUsz7Mp8BX6PxItnslQWrIiwrJEulqYqRK2VyfiEdghYSJaTqE7sNktN6z9XImx+tZUBoHVPMGrDEmXyjLkWJHrjkj0sO6r5VOPJlxZ0ElOt+fMlVXr0dddTAB6bAr5hOW5Y+WmNjotJygV2KD6BpYZdIflR70pY9Kb9eCoMZIlNdQd8c9GOYwl2ZVq+2QEdu5Um6irvFffEC4ZedF9X/VMAUyRorD8vKnRuiiwrflUUsiCzMT27llN8QJ+lUGOTchSZWUl2RGWn7uVTkGqiNxqQ/zUA8lyIVp2NyeNe/6Kg8xmj6qVlc03sbtajhERKkAOy26FNWiFUtJgfat/v1hgRAZjhemr4U8ApzRsaDmx18BeBZ1p+bwEw5G//FhYL63HAGaYjdZ+lWwEEMcy3Snbzfs7XSflI2CN9+GQejviHtK6nq9ItpHKn9jl7VXe3YO9m/JWyeN1F2WkWAPW928j97Vk8ozW8BsphU5S7aMc75ewa67aFNYg2vl7YM8caU7AsucY0oTV2oddh5ufuK0tBfPC8gsNg0qqCKJlmfNUSJHYX1gvraIAcgAIuIet2gAij8G0fDoarxbbo252fDi7lYXmKl+iZT26SuqdCtLaSs/j8WBYXWcCMXz929qztRQ+mSYBR12U39cK1/PjonAP5E81Ea0tdmQjcFofw4u6BSm+cvvHV2CFk4Y4PGDPzW0qpC6ybMiodsY7pLhAWb83b519lJbo6H36PDH7bidrvrORjOeuk84q8nrPKps3dvyqp3UqyL+/Lhl0KcHCQ6K/WdalS5+C7Yz9DVBrVZoTs/qEcaVKZmpkrHpexXRdeh/7V/mj2voiIlLkCta25OMadAapj8Dy7jpbt+ULu8OJP/eQxZDkAa3zzjuGQIa2UFp+GIwWFKYiy7PpRz/iDIdlIyMs4e4lhSrKZy3DUv8oWsuvCSExJq2EWZzGTmCrwtshb/EqKhcwzyyD0ja+SILpNd0sLH9uosJxl7TCSgk5g8WapJeLSWw5YkDkjhSWdxRJcsmqDoxgy9usgw0sJNmwa/XTjJVqquyA5bMRoZUxEnu2L4VgaXMqbJxUN3RYcdfDegl4CXj370V9VjqULVT4RMuGcACruTvQ+sKSISpsH/V9s9St0Bdjt10jVR3YJTVeWk5/klgKyKYcRe/eC5w830o7o21X4d6jGfTNHs/9g9lZJwasFBFoWSJKJRFS1Xe0/DJGWVht6bT8CJtUjtD7hQtmuWRUo5j50TAn37kd/rMihJVit7Z4s7K8XxVmbKfx0oHsIXEx8tf3B0WiUr57pd7FXR9fgQ1FUu+iVstAqDxkn9+6LNf+Iwqz6u+bvfUj9MKjWH6xm7Jpj5fA3my6WVhfF90jC9NwzrSJDSCuUrJczbuh6o2fYJ2b9NUg3VwtYLPT8QtXz+/KfbKn9gvZSrYlbaW5WnAijwpkaZhBQuTVkYKGSRoMFk6p03ELLUGHbFN6jGxba9ILQw2jVYDSXKXXiKoO/ToM/+zsSaPyBUtfii80s9C9T8OqG1HhHh+bhlmiBrstq5sbDXPqAvJ0xSC69DXeSMxeDXIYblsdQaUZIsgM14AbSHiL4p4cGz8eP3BtFdagxp5ZGIDs2fOUH8gc0ccPg2nxIDTMqWiwJY22SBiO5DuYSJQABA1DrB5M9+l4RcOsCIMptdGVzbMaeIPK9tJLudH3ws13qaqXogpxI0JF7Jkjo7vk1LgViX2VW56eanMhkkFHdZTUwWNE2N4vGTo66MCqpgBhxHavivuwTM5n5EYq3SY2AH9jJyboVvVHdXLSM2Rj5YFSS/n9tmYom90UjWpmC5ss1V0pWDJcR2bc5UoVdhjL7PfzB45Oz/7Fw60nM0jZLUnZ02QNZtA/pWQB4xWmnGSF3Igoc7iaCTWZlxYrhPoAZtmZkYxpCn/D2iakPUNTXpTwEGA39WUzYsMpWEnLnMcnT+E1N3r2aTeONz/+yiqNsMwWNelF7xTCxEtwYoSLTkFzH2n90GeVU+DKlRe+tqLS4zrmyyIfPBIT5HC/v+UiHzvbthYz2NePxExj/zDe9foJ7kwJNqTxrNfPyUDo2d1s78BdiRid6/pYLDbWEQ9jOsoEcQokMqpscelN37UMb2gxIR+L5N3OmVtsmhKryj2uSm0xHfxPmw+nRruiV4YyBWW6kBiRq2VeOhslPZHkU2lXac5/J3KUlarvfoRhg6op+n+uEVZYjB1v/ToXXve1KYSsyE63wdMVCsDlN3BnvxBVHZX4GEWVqH9ZJlcIdPYMDxSzSK3UstT22O1krdgetPGv7odlJetWMm2WJLcoOSFNdRjDeJFEdjW5ouE/Jd1M7XjX6VsvqlKl9ulpTneDyKONDsYwWWogsRQo1gFHzhRrLZ6HslCZsmvuG7WQpiWSOUr35pltz1POcQK5gRy/yGG8uEAq5kfDTrdG3Zw44VGFwiOH9EEadYzd16QEw9I1ZzdEJSAp4BnXnJlg+OvUaFE+Qtgq26Q/iMRdxk9Ly9ghjxyiRrKU20Hbbz9zrpt2wLdd5eJFOaodSL9thGm8aJeA3Z1yANHI3l2QSizxxWEYDiIcgpLUf55IjLAYkdljjbX+L23LRdE2LZU07JTsLL0NZ6RtVzgUXsuKbZ6GOVYu+jXSwKZhtDmIXNHQk8ay05z8jxjhNPyvL8wG1X7bWoXFmmpJGwxur48YHmFbamowmomOLFZHqz6B9dImpE7kUK9FZldMwpnIpbjloDSWm+OsOp5ZfrwN/5LIIaX0MWY1ohJEZo8PxgfMSY7IpP7QMCfvxYJexZAY87WTl2eu2CaoQGVX17GjHUSU17r4BJCnSnuXhnUzB4tVE+nKnIgkUymQ7ZoUDZH999e7y5SF85+DE4Z9n2wmF2kDGE+NeMAYcuB1aNiVkD1z41uzWmQ/V8JJ9k5ckIQgNy9wyFeNJU/7/lkWa9IDOZb94hMTLEbmpIip/fU9xfSdGCRG14/IW2PlZ328vybW6diAYGzrdcwzdYCeFF53sxIevlL/kzx0e+DDbV4hWzcRDiLnGSpztQXqRC71QIbhGPM49pUlTgcNI6AdyBU/CuP4a+IIpPK/6AXnkToBhVqI/XWMD5U+UmfIjaU1uvpU03iRwglLRcrFtcN9dACkgrG4glgkDwvx07MWEwQKpD4lFvlldCgW1UxVdw3DMfCIPDW+IPWd/TV5do9nh2EXw7UpMhDI2V49kQib0TUFxnLVAkRm+cFiYwv706eIDkTD3+RpTXEystqeXu46SxnZdaziFZF35wUxNe0AvkUbOgvq7SIT4ZUIpZcyTdadyCqpF2oP2qV4U+0yqtfgaNojGMU94/b45e0BkAtghCdhuGZoRK4d75OG3ShZNhvHz6iftb8+upKLMI5982ToxLpKw24u2KPmUAFkZM4Mci3JT9Cw0ahNTaJ4S9g5rCvFvgRNhYh9Gl0eItlOJZDjvoqCCFuiT9MwmVIis16L7YdNBgPIu5RggdFN3ozIk+W7MKxvtm92lWSn6VdSfakMUgWT1Al7wQ7blUbcsRYXXyfyaNOBse2BBQ8gz5niaXbB5ALTVeLYqimNAHIslQ3A8LskBlCNWRMjySJx6gu3BIZrcrF+bk3RsRDRdNeEryHpPRomnwzkwPFc9V2pB/TXD3RZ3xFVSbM8BQoJG1s5PRg2TBrDInJ67DTmQ75nZ1/x40jHDPp2RUev1yhh6JW9b1W5UpfTgI3Qb09p1xI6jR47tAjBmsVuGUDslTVBbd+PeyDFNMJxtOwo4QwaWT3TbXfMwGIS5XVDqMYGtrG8CzurE0Zaai6dsW1YrzK2AHbVnNHqNjcRTaCVXaJlCImBbXLBaDkt0cBiBuR1sejZ4HHhhNHAwVQwilOBXUP8flo2jFmpdyq+fFXLL4OtrJnOYpDuBH6WSkCaihwiiWmxq6S2d12ZkjTY1lPZnD67/W7shrLyutO1lSR2p8g0rWvDn5U6icoJw+pG5IPYO2q2osVVfa6H1Q1JRGc/E3u/lMEdv3roPjzEGqlUaaZ8rV+gWEn/W2bQhnWQowgg6z3YeOidI4nujAKymMquTu3wECzs8ed7dtuQbjst10o8sDf7v8HywQ02bT6/PUarE3AIbPunH2mbNsxNifubzSWxnthjFzWlFZZlGdizB04AZ/Y0pGVY/oFd2VcL1kcaiOfdmxUBnBMee242jITlVz0S/W+S95cTEl1SyV+/MvnNsBACu6SSE5b1s4k4+R5OslWf2MGuz0mJL05JKbBdHeBq9MB+8OwDOCQNF5afkliMxEAPy28/oW4pBnJncNJjj1R5wzJ06ZU8++TkK6dvsCwe1UuYoSBjsVf5q7BebJQVfPh/uOjl+L0SP753kpaKdwfZr2BmW8I91kubLIDzt23CzjrpF/BII4apYafmuyJnXHuy0ItrqhHY2vJVHQoaeuz6bXZ51lMaU8DVbgLt4995sn0pvFxDhtuUDJUq53T76GZsPyP3rlZw/+BfI8E62zBLMXC/UdTpNFj3D32uCFPZNpTAYQWW0Ns0Ewk41s0RZ5tk7B8MSSnzNKf1SJzCxbs7zVvgZp6up2NxEKfTyWnbjLD9Q1XLOMXcZQ6jm4oK2SznGuLqDnmCkecBl5ba9D1v1uNWlz4jsiUnhIuW+8r0IZLiV44JAm/1ps9yzWMyjEROaQjCcH71Dseh/XoQH8iZdIu+3IF9k4gysylvmcZ52NmNVrPalZbs4KJkAUZpxqPfZLX9Nm5ZH8i1VrZOie6ABhlqbUTu6rpbEdmySAOzwpwmiDyinNEwIZ1AZpNXnMPMSWKTca9YAan3huyxyUXpIuRQ9MStavQl4tdZnmqfnQ3dYjFnTMXk3zc7Q+ikzMCOkf8DksWY6tNQuqHqEll1FKFhQk9EboXIYHQTCd8khLQmvkdZxvEgcqtIrXEkWSQOcCpQ2LZtHZFbWTbKdpgczY5OALHpdfmJDnmknt9J3XHvs7OSIa6Jg5ZhoAHZ1C2YhgufErmS8vHbDfKJ7FWFfF0qIw55xd7hbDPUss1ah7nVQuBO43dvVjDcWD/xNo/hnBB51CeRSvp2t+y3iVpKL9oEyYg8kjajYdfPUff91cef5tSxKTevBXawNsN6O5gUUuKGYXxSIHdVN1cYx+5xcFl1MoBLWk3QfpOfUEQmObWbtpObstri+bNHql1tsBk1STOzvtx6ZvRbI8XMFpnuifi2JWdcbzX1i0DSmwp3D86Iyf4QmfKF0WjG3meP/CFZDUx2WuRVcBj+gvfS5sh2dGyPbah6RB7pL4RvYX9dvVGCVrH9W5pFOdnovm297NByFtIJWxGJS8YImdU1ZiVyqbSWPEETbN8hXB6rN4nqdj+aK8WUabz6DRC2JHIHwynhbgqLi5JKhXGjT7pJ5NBZiowO/zinqvvj9LVlOzgVMdIo5G03uEU1CXEqmovEE7nU8IacCsMnAZLlgeJU9Gtd39Uy1kfD8HOIXDovwbjWVaOqepPwdHO5GCKHPAoaJudIJA7SO5CnGs4AkVf+DAw/3RZZfeJ+VFfYQWRSklhXZxLNOySqUyAbI8V+96mMIw3v2JAAFwOYhr8mGyaLisAKfIfES4p1gzouJhxM5BYBj6LapkQcB9KyVSNAaXaTSwUSu1oc9zbb1rtRx0O18tfUAbPH4ahACuRywaHNA3iNGCkNeyQO0oKIEMvp8/IwXkQXp2GqY4HkNJZusg07EjkVydhSMXLIrbMGDRsMoNJ45HqiD7e95sm+azAcH2D/sKQpBhsJceVB+wmYBjz7ONjTKyt4Izx8SJdxw+PA14+lm4ZdEg82yvguhydiN9nP3PJ7YfiIyaEGYVxz1Wa9L0auYxhz0hnSIJFTJ00aJgdF5BFdn4Zdug/ZFfGWOIjts9+VktBwO+2SiJEhDT8aJtBN5JA7QcMuNZf9UaOIFoZ9osucSBRkYa+xCx2cBOWWb6f/bZFbCsgwliEGEHlXXvNuG9e6o0n/iYad7OzOE5smk1g+Tsc26SqCq94FunPKiYXRbXwDXq/o+jQMYVLRvyLJnyJeoMfelGDtFC3w2H+oDr/c4zd2FE2nUCo1WdLAjv2rajq80wbEVhKEPOliPXCW4/WSNa8Yjf6dqSFFYK/rMrSDXyARYFrbRqjhCKVgWlgmPxex2JLCpqSd2kh6DYXOlPW0NOOI3K6u4Cmtj3tYoyd7YI3p433sMZ7Sl/jWfuwAkR2Yadntt7LhnQKeuJFqCvYYFx5q+iTLOmnBCr4puFdc5n5Hg3K1UaHlGgExjozvJkYALUMBCuwU8ScsG4Gjwlz2fadlDx411Jszt8th6bE96yFh+fhWKKxJzYaWXfWo1aFAC63h8w6Ur8v7pZCdXUv6xbKgd3aHk+yISH0TTY96a65nvKL6WWRLyz8bECclzDhJ7TemNLB4AbBcrRyx7aRuFKzh12rNx8DOMcy6c35wUIyR0/c2ccETie2Z6nAuxnyou1RS4MryiA97gm+lS1l58n6rRN6lTsTlLBMTPdS+GbFNNfaee7/Rw0bS0nRiR2kTD8Y7mlXuGw0TRTsMhersC8MJgJ6I0MSmNBmneo++g7PaEJl33emKfQ/b5YhERMPEWYnc4kvuakk5QPYuv3jT63BPxHqxGCE07H2SeZZKlrQ8tmGJSEHTvrpZt4mdeVSm5Tr/EnubysEqMyLGP7jUgihOMub+8KNHeL1Ns2teBv/jtNq7E4UHLpRiGK5fr4Zol5WRWxIl99XUBKAjX63bTBtxpwp3DNPy/ozk9v12Avvrjw6OAIKGk6i4pAtI8qI5Kj1xktXCvj2erwP+iEpbhitfv6xsaYqrlJfu7/1hmiyO1t1Rjy47PxVVLSho/veLTeXW8desHheH6eSvl/VSxr48HcdFWKP4II0ANFSkcIYTAgNuSaSfi8Dza54zpTJzllFPuEHXFhm72aEGr1lCHUcZnL/+aC1VaVwar97YhG3V+NMwQf4rom2yc7dxgy8110eK0PdhnMob6uAp076HiY4GUlKtNF49wG6wVeX0UYjAPk6LLxfkUnfCurFuiuPxS6J4I6NnbrjI+9XcizAcwkT/3NsEf26oNf/KNk9DrCXyqpyK67Kp5w2kXiA++5jPOVd7b+lq275KV96oHMzpKrmIvFoVaNghXhkmkROoqMHjJmdyKthp3Lj4lzyN1G5dy80ahnwkS3KW8b2IvOI0Vuq8PqpvLqVI1BOL5GvjeBFZ5Z1QZthuIRTX1yBnnPc9FzC2RBHEgxs2PZEzxSbJt7LfZa+uWQPDjwq4wyKmM89sHyccDSJhmLMXkSG5RiSu/dx7yFhXnwCs9caJIfKksg0dbo9kM1shnQIAkGy0F0PotmtybUROJaQoFWgi1URu1U7QeDWNIeyqBJ6G/TqtVPXigXFfxfKEddWuUvHJuJk35FzipBuS2m6w4YKKCJDsbEIvRMIxi6NI247AQ+QRy7pReOD5ftg3IZ4CxrTLBclFJ1lGzSMH5YKJHHNbn7SxhX1cE4PccMKJPHKx2MPFRDUvyUU6h3CJfvWfI2wrTknDrkJ82Fii2dTALoDw/kVsg+GEyoi86ozefsWUnkjGuVJVRuU9f/fJ4X7EBWm8Gg0GTBeB8WySdyUmI9h11Ss8pWTru856iPe5gkeuEGlhz2PnWrCAMC/I8sf3BY9ovzDuehCYCbuqj6Zxng4w+VHha7H6oRpYV+MWkvjtcP0fNCo2YnvurRieInLAuIYlQmRXIxIa/gWyrXR8u9WcJCqRyWiHsUykBkge2ePBt4R7Ho+DMR2DmYZJuwB5s+UaDEceI3JEfigMu2limqjKpd/zbEp1qYGjEioYwj9gveSBc5S3dz0YWRYXC1uXm/KMYIafEKFMt7VR90f8mbpc/oiH2CWhXAo/2BMqMz1X5+JMnj6RvShVMH0zSyJTRpqGPVnMkZ4PKUwmhnpJQ9JJisZ5fkSKt4uTM22LSiKv3OBJvSs3caK5amrROFW9QKr6nhruptiByKvqexrv4zCHkKIWO5Vfnxc8W5U+MI7JKQPJXSveOXsMv3/6JtGXfHQTAr4snJD8+WLo2oZDSJwJfhG7Wbh3voLhTSQMk/C57GevsvpFNvRzg2NfeUU2R3uW6xA21E2Wxn6+nDVTtWlhMhjZLiKP5izLQky+m7GiKnn8JQf29dPsRBw8JWyD/m2fqc0riEBuhdykRkUIinHi5+6/2QXmn5ivvSAmcwzCONq/L4jNV8yfKN18wrCXT5XA9GqY5ER2eS/YjqS387jgWSkqkn39HrCrBBcM12ECSHwKIamD9RyElISOWcweQCYVReRWU0YYrgEzA35bFNk997MHF2C/pW+bxHi3PuxdJS1Iw+SfiGTn2UCmbuETSWqOVEfioPm6yZP6eyzFsEcJrHFzSHVknvsOrZ4983f3NFkfIlNpZLPU9zkkTmmi69OwAZzoChckH/bFdl+QylCx1lHjztAtiIxhS+RyCRIir2QhYXTrABwyYZRKacf6ZvCipKoUaV9/zSslOhhO8TKQ8pxpWAfgcO2J0PBoTnkdyJmaMGdmw6J3SLqsJE0VETj+/tG5zgavbFmyK5FjZpB7LJvFYd9kccB+i57eyKzcjdCrfRwKZOma8xoOGJFX8UwY05D0GJBPgSwapi5JofsIgBw2ZbYf6BbRd8+vVO/fX/vtClAfCpe6CzKUEzsdDXtqYHNDtcou/RryDZFjqss7Q7/+1494jCQQv890+FfxA2Hs90n8sh1DXI06125g3PqbBKlr2HzEZXCKA4OGf2osKwFgT1C7FjF0fnVNKwxB5JLbzHiTIVUA2YvERWF83Cdr34L2hgO8PfZepj/j1/sYL3E5wpZ69cKQTuPfYeO08NtpvOMGnFRTskLNSdQQOeRd07BbHhwqpexguHq6G+r1kYWBUV/twQg7ktq5Xl6MWTRycoiE8fbTyMkO/5CGeYdnS96ZPePfkStsDEpIw1BNxAO2FdaA4egFNwqVm5DXSfwwf1eKsk20jt1pyXAS4Tkso1YW2KuGAGH53BN2nCyxxwrsmqYGFueRxPb2jo6xf8BOBiTLoEyus+2VKkuw3hHBaGuvbCMte1BkxcDMfh9Ravu+KGe1Eqj4pD7RUcgWS2JpN8lsltWebNFOhqBP4FL4XdgxnbBrYJN5S2t+fChWU+nBMFVsXIhM0ZrNHuhU+Pvd2R+UVjVlDJGcLsm8hHXsMZzN7MX/igb31k+JxvdiuRRyon2Kmk2Glc3GH5/fJAFXqhj8GB9Jcibc87rX5xjYzP63ATwsUyd71U5e2WVaPn1a/xnlzB9/pf9ban7Rsp5YjZyxEvZsamXHDivxMrk/qonM8p91hqOCQvMfmFof+RJYlvDcB0jv3tnRHeN9vrOPdfaRZN1pyyEDO272tJrsKPW+6Lonu/+s6ypmgwPxK+1U8d8Y9mJgI5JTZFl2TWUoJzXM7rnvaA4wbWVr7JJ9k54Xbb8NWmiN+n6tjQKAYjjU7Cv3AtbsiNiCBWJ/nceUlCNrw++fbEMhbkAjlfa9e9DBX3kDoxqySqPyk4CwrGdKB3pL7wJbrI7rr4uOopECaxiqQ2vZTTisbd48XraEnJiILe55bslvCcvQvoNU89uFmdZLvjSA+OpJv/k4f0aL+ZYyJ8nLfV30zJq/nm0uzEWvSmAq1xS/vbXxzxcl3/iDLDTEJCCh/pot4I+aThSmZ5zE35+f3w1+dteE+88Pe3cpQDHMaQy4qcQD/ppAE3BHMQkckk3I7A+PK3Jr7Tn1D5VQi6p6rnFT/lAEpotwNbYr0/7DZjdKJcDYJpv5J1rYxF4Iw2miArmGsmCkHNjvx0NQOHHwALvxpv8QoL2z/7LAn2NiL0WDWaFl4gNA3nT8adj3OSimw2vSMLPiD9twiFIKw0XY/kTmMbbDYHK5r07VCAk4jO2Ej4A8S0nPwdOW+/U4gCp31ly/RCBnaj6ThG0iD0CeIXlkGmZ3A/JuFauSeG4crD8/OKgrMAJjmzAXkNgn4yMuij7ZazLRrurvWc3WTuRS7gOGKyf5w/JwUcWYEjCe1R/mhtQRGsY1zvsf6vOv8KxgHP/sq8prpmFH8sJOIV19PLx/8zsbVFJO6rgxv1lzlEL02whL/vmJ8lvVX59qRwgp/0o3zC3B1SdyzRPTfDMG78b8vlWBpk3BSjeST63i5dMwGRkg4R2pOKENJ1bz5yeoS4GEYddPaqsrTr6b6xFK5NGCcCj1bncsZltabkX2u+NlKmd0KORtn/1etbemYbyaPwzAFil+89hukW2rSxENw6wDkmSLCJGx+ay95mxqARAdId2ouyoQjxJXl4IHEv+oJzqMWljklFMcpwQ36iL2k6RzGu6ZqPW9ssQWC4/dZVksO+dv2ey0c4TBRFVN01p2Z2DbyZaRs8nYp8WeJhUiWq7TfWCnhPtpHTuua5GUe5Fl6Lx/MkygEtCSQv1vbMPJX8R61uC4/ZnFRnI5aDVzWP/zI0VAnYKPVdUI7C15sIQ1H6dgAm9qMNMafpDV27KWkYxcO8gZtOoaOLSMi/+Hx9QgFxdZhglELI7fKfTMg7gdDDwy5ZFEC6jD9iVnht/MaRwTC+8wD+PY4Uzum9h9FXemteyGEBUJTfcLy6hTBTZbVdBa1hVhw5qQ+ghr+2/cUlMgrOHfWZBApfXMvkB2AlGv91fakilki8V8z0IJznx7v50Kj1vYuox0z5+oLlbaj5ajIP2JiuGsE+lsW2mPTJ2nFtV/UH/D3wP7+agmeV2n6kHs6XqrtJofO6OPnTKffXiXj2LMYoFX1mSZbO2fEGPOunNYrv6eWPhTWsxoWScNiC1CLa1leKZxJAVAUtbbEhr+sDH8VZMoio1tEwAidjT1oQ7Lr2c4mIysi2HBn113JM0a2MsgpMOuKMMilmovJoVBLLbM4LCF5ccDBaJUsQHLBWz/RCGPQmU1jgv22dbO7jO0nPKssEPrAyyXFSCW+sGq1aGuxxv7r5/gyrw/1r9+sqlxLa4X07+iaEz1J66zFXBHwUGOQYu7Gm/V9un6FwtEIjTYynoxVAGiWkiJkg6zqP2LdRoRT/oVKfz7xXJt6Mflkv7FSlv1kKxOqO5f0WQ0YhrtmDDJv0iCjp10ZKbjhWNrkiAsN1cr9S+cpeWErX5MwOlfpFtmmzoXAv4XD6rCHaduCdxVI51zndLzv0Kr5SjYU9w+gDeD06Fazdc9XjP5/wXXfBBQljMCAA=="
)

decode_blacklist <- function(build) {
  b64 <- .blacklist_b64[[tolower(build)]]
  if (is.null(b64)) return(NULL)
  bed <- memDecompress(jsonlite::base64_dec(b64), type = "gzip", asChar = TRUE)
  path <- tempfile(pattern = paste0(tolower(build), "-blacklist-"), fileext = ".bed")
  cat(bed, file = path)
  path
}

filter_blacklist <- function(peak_list = NULL, consensus_peaks = NULL, blacklist_path = NULL, genome = NULL) {
  blacklist_file <- NULL
  if (!is.null(blacklist_path) && nzchar(blacklist_path)) {
    if (!file.exists(blacklist_path)) fail("blacklist not found: ", blacklist_path)
    blacklist_file <- blacklist_path
  } else if (!is.null(genome) && nzchar(genome) && tolower(genome) %in% names(.blacklist_b64)) {
    blacklist_file <- decode_blacklist(genome)
    info(sprintf("using inlined ENCODE v2 blacklist for %s", tolower(genome)))
  }

  if (is.null(blacklist_file)) {
    info("no blacklist provided (pass --blacklist BED or --genome hg38/mm10); skipping blacklist filter")
    return(list(peak_list = peak_list, consensus_peaks = consensus_peaks, blacklist_removed = NULL))
  }

  blacklist <- rtracklayer::import(blacklist_file)
  info(sprintf("blacklist: %d regions from %s", length(blacklist), basename(blacklist_file)))
  removed <- list()
  if (!is.null(peak_list)) {
    before <- vapply(peak_list, length, integer(1))
    peak_list <- GenomicRanges::GRangesList(lapply(peak_list, function(peaks) {
      if (length(peaks) == 0L) return(peaks)
      bl_matched <- harmonize_seqlevels(blacklist, GenomeInfoDb::seqlevels(peaks))
      peaks[!IRanges::overlapsAny(peaks, bl_matched, ignore.strand = TRUE)]
    }))
    after <- vapply(peak_list, length, integer(1))
    for (nm in names(peak_list)) {
      removed[[nm]] <- as.integer(before[[nm]] - after[[nm]])
      info(sprintf("%s: removed %d blacklisted peaks (%d -> %d)", nm, removed[[nm]], before[[nm]], after[[nm]]))
    }
  }
  if (!is.null(consensus_peaks)) {
    before <- length(consensus_peaks)
    if (before > 0L) {
      bl_matched <- harmonize_seqlevels(blacklist, GenomeInfoDb::seqlevels(consensus_peaks))
      consensus_peaks <- consensus_peaks[!IRanges::overlapsAny(consensus_peaks, bl_matched, ignore.strand = TRUE)]
    }
    removed$consensus <- as.integer(before - length(consensus_peaks))
  }
  list(peak_list = peak_list, consensus_peaks = consensus_peaks, blacklist_removed = removed)
}

build_consensus_peaks <- function(peak_list, min_occupancy = 2L) {
  if (is.null(peak_list) || length(peak_list) == 0L) fail("load peaks before building a consensus")
  effective <- min(as.integer(min_occupancy), length(peak_list))
  if (effective < 1L) effective <- 1L

  all_peaks <- unlist(peak_list, use.names = FALSE)
  if (length(all_peaks) == 0L) {
    fail("no peaks remain after filtering (all input peaks may have fallen inside blacklisted regions)")
  }
  disjoint <- GenomicRanges::disjoin(all_peaks, ignore.strand = TRUE)
  per_sample <- matrix(
    vapply(peak_list, function(peaks) {
      as.integer(IRanges::overlapsAny(disjoint, peaks, ignore.strand = TRUE))
    }, integer(length(disjoint))),
    nrow = length(disjoint),
    ncol = length(peak_list),
    dimnames = list(NULL, names(peak_list))
  )
  occupancy <- rowSums(per_sample)
  keep <- occupancy >= effective
  consensus_peaks <- GenomicRanges::reduce(disjoint[keep], ignore.strand = TRUE)
  if (length(consensus_peaks) == 0L) {
    fail(sprintf("no consensus peaks present in >= %d of %d samples", effective, length(peak_list)))
  }

  consensus_ids <- paste0(
    GenomicRanges::seqnames(consensus_peaks), ":",
    GenomicRanges::start(consensus_peaks), "-",
    GenomicRanges::end(consensus_peaks)
  )
  occupancy_matrix <- matrix(
    vapply(peak_list, function(peaks) {
      as.integer(IRanges::overlapsAny(consensus_peaks, peaks, ignore.strand = TRUE))
    }, integer(length(consensus_peaks))),
    nrow = length(consensus_peaks),
    ncol = length(peak_list),
    dimnames = list(consensus_ids, names(peak_list))
  )
  info(sprintf("consensus: %d peaks present in >= %d of %d samples (%d disjoint, %d kept)",
               length(consensus_peaks), effective, length(peak_list), length(disjoint), sum(keep)))
  list(
    consensus_peaks = consensus_peaks,
    occupancy_matrix = occupancy_matrix,
    n_disjoint = length(disjoint),
    n_kept = sum(keep),
    effective_min_occupancy = effective
  )
}

count_consensus_reads <- function(consensus_peaks, bam_files, bam_paths, paired_end = FALSE,
                                  dba_object = NULL, sample_names = NULL) {
  if (is.null(consensus_peaks) || length(consensus_peaks) == 0L) fail("build a consensus peakset before counting")
  if (is.null(bam_files) || length(bam_files) == 0L) fail("load BAM files before counting")

  single_end <- !isTRUE(paired_end)
  peaks_for_count <- consensus_peaks
  bam_targets <- tryCatch(names(Rsamtools::scanBamHeader(bam_paths[[1L]])[[1L]]$targets), error = function(e) character(0))
  if (length(bam_targets) > 0L) {
    peaks_for_count <- harmonize_seqlevels(peaks_for_count, bam_targets)
  }
  overlaps <- GenomicAlignments::summarizeOverlaps(
    peaks_for_count, bam_files, mode = "Union",
    singleEnd = single_end, ignore.strand = TRUE, inter.feature = FALSE
  )
  count_matrix <- SummarizedExperiment::assay(overlaps)
  rownames(count_matrix) <- paste0(
    GenomicRanges::seqnames(consensus_peaks), ":",
    GenomicRanges::start(consensus_peaks), "-",
    GenomicRanges::end(consensus_peaks)
  )
  colnames(count_matrix) <- if (!is.null(sample_names) && length(sample_names) == ncol(count_matrix)) {
    as.character(sample_names)
  } else {
    make.unique(tools::file_path_sans_ext(basename(bam_paths)))
  }

  if (!is.null(dba_object)) {
    dba_object <- DiffBind::dba.count(dba_object, peaks = peaks_for_count, score = DiffBind::DBA_SCORE_READS)
    info("DBA object counted over the consensus peakset")
  }
  info(sprintf("count matrix: %d peaks x %d samples", nrow(count_matrix), ncol(count_matrix)))
  list(count_matrix = count_matrix, dba_object = dba_object)
}

normalize_count_matrix <- function(count_matrix, normalize_method = "libsize", consensus_peaks = NULL, dba_object = NULL) {
  if (is.null(count_matrix)) fail("count reads before normalizing")
  method <- if (is.null(normalize_method) || !nzchar(normalize_method)) "libsize" else tolower(normalize_method)
  if (!method %in% c("libsize", "rpkm", "none")) {
    fail("unknown --normalize_method '", normalize_method, "'; expected libsize, rpkm, or none")
  }
  lib_size <- colSums(count_matrix)
  if (any(lib_size == 0)) {
    info("warning: some samples have zero total counts; setting normalized values to 0 for those samples")
  }
  safe_lib <- ifelse(lib_size > 0, lib_size, 1)
  if (method == "none") {
    normalized_counts <- count_matrix
  } else if (method == "rpkm") {
    if (is.null(consensus_peaks)) fail("RPKM normalization requires consensus peak widths")
    width_kb <- pmax(GenomicRanges::width(consensus_peaks), 1) / 1000
    cpm <- t(t(count_matrix) / safe_lib) * 1e6
    normalized_counts <- cpm / width_kb
  } else {
    normalized_counts <- t(t(count_matrix) / safe_lib) * 1e6
  }
  if (!is.null(dba_object) && method != "none") {
    dba_object <- DiffBind::dba.normalize(dba_object, normalize = DiffBind::DBA_NORM_LIB)
  }
  info(sprintf("normalized counts (%s): %d peaks x %d samples", method, nrow(normalized_counts), ncol(normalized_counts)))
  list(normalized_counts = normalized_counts, dba_object = dba_object)
}

plot_peak_upset <- function(occupancy_matrix = NULL, annotation_result = NULL, figures_dir = NULL) {
  if (is.null(figures_dir) || !nzchar(figures_dir)) return(NULL)
  if (!is.null(occupancy_matrix) && nrow(occupancy_matrix) >= 1L && ncol(occupancy_matrix) >= 2L && have("ComplexHeatmap")) {
    p <- tryCatch({
      comb <- ComplexHeatmap::make_comb_mat(occupancy_matrix)
      show_plot(ComplexHeatmap::UpSet(comb), "peak-upset", figures_dir = figures_dir)
    }, error = function(e) {
      info("warning: UpSet plot skipped: ", conditionMessage(e))
      NULL
    })
    if (!is.null(p)) {
      info(sprintf("UpSet over %d consensus peaks x %d samples", nrow(occupancy_matrix), ncol(occupancy_matrix)))
    }
    return(p)
  } else if (inherits(annotation_result, "csAnno") && have("ggupset") && have("ChIPseeker")) {
    return(show_plot(ChIPseeker::upsetplot(annotation_result), "peak-upset", figures_dir = figures_dir))
  }
  info("UpSet skipped (requires >= 2 samples in occupancy matrix or single csAnno + ggupset)")
  NULL
}

df_to_granges <- function(df, source_label = "table") {
  if (!is.data.frame(df)) fail(source_label, " must be a data.frame")
  if (nrow(df) == 0L) return(GenomicRanges::GRanges())
  c_low <- stats::setNames(colnames(df), tolower(colnames(df)))
  scol <- c_low[intersect(c("seqnames", "chr", "chrom", "chromosome"), names(c_low))[1L]]
  bcol <- c_low[intersect(c("start", "chromstart"), names(c_low))[1L]]
  ecol <- c_low[intersect(c("end", "chromend"), names(c_low))[1L]]
  if (is.na(scol) || is.na(bcol) || is.na(ecol)) {
    fail(source_label, " needs seqnames/chr/chrom, start, end columns")
  }
  starts <- suppressWarnings(as.integer(df[[bcol]]))
  ends <- suppressWarnings(as.integer(df[[ecol]]))
  ok <- !is.na(df[[scol]]) & nzchar(as.character(df[[scol]])) & !is.na(starts) & !is.na(ends) & ends >= starts
  if (!any(ok)) return(GenomicRanges::GRanges())
  gr <- GenomicRanges::GRanges(
    seqnames = as.character(df[[scol]][ok]),
    ranges = IRanges::IRanges(start = starts[ok], end = ends[ok])
  )
  extra_cols <- setdiff(colnames(df), c(scol, bcol, ecol, "width", "strand"))
  if (length(extra_cols) > 0L) {
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(df[ok, extra_cols, drop = FALSE])
  }
  gr
}

save_chip_outputs <- function(output_object = NULL, dba_object = NULL, consensus_peaks = NULL,
                              count_matrix = NULL, normalized_counts = NULL, occupancy_matrix = NULL,
                              diff_results = NULL, csaw_result = NULL, anno_df = NULL,
                              annotation_result = NULL) {
  outdir <- if (!is.null(output_object) && nzchar(output_object)) dirname(output_object) else "."
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  written_tables <- character(0)

  if (!is.null(output_object) && nzchar(output_object)) {
    object <- if (!is.null(dba_object)) dba_object
      else if (!is.null(consensus_peaks)) consensus_peaks
      else if (!is.null(annotation_result)) annotation_result
      else if (!is.null(csaw_result)) csaw_result
      else if (!is.null(anno_df)) anno_df
      else if (!is.null(count_matrix)) count_matrix
      else NULL
    if (!is.null(object)) {
      saveRDS(object, output_object)
      info("saved ", output_object)
    }
  }

  write_table <- function(frame, name) {
    if (is.null(frame) || (!is.data.frame(frame) && !is.matrix(frame))) return(NULL)
    path <- file.path(outdir, name)
    utils::write.csv(frame, path, row.names = TRUE)
    info("wrote ", path)
    path
  }

  if (!is.null(consensus_peaks)) {
    bed <- file.path(outdir, "consensus.bed")
    rtracklayer::export(consensus_peaks, bed)
    info("wrote ", bed)
  }
  for (item in list(
    list(frame = count_matrix, name = "counts.csv"),
    list(frame = normalized_counts, name = "normalized_counts.csv"),
    list(frame = occupancy_matrix, name = "occupancy.csv")
  )) {
    p <- write_table(item$frame, item$name)
    if (!is.null(p)) written_tables <- c(written_tables, p)
  }
  if (!is.null(diff_results)) {
    full_tab <- if (!is.null(diff_results$full_table) && is.data.frame(diff_results$full_table)) {
      diff_results$full_table
    } else if (!is.null(diff_results$table) && is.data.frame(diff_results$table)) {
      diff_results$table
    } else NULL
    p <- write_table(full_tab, "diff_binding.csv")
    if (!is.null(p)) written_tables <- c(written_tables, p)
  }
  if (!is.null(csaw_result)) {
    full_tab <- if (!is.null(csaw_result$full_table) && is.data.frame(csaw_result$full_table)) {
      csaw_result$full_table
    } else if (!is.null(csaw_result$table) && is.data.frame(csaw_result$table)) {
      csaw_result$table
    } else NULL
    p <- write_table(full_tab, "csaw_regions.csv")
    if (!is.null(p)) written_tables <- c(written_tables, p)
  }
  p_anno <- write_table(anno_df, "annotation.csv")
  if (!is.null(p_anno)) written_tables <- c(written_tables, p_anno)
  invisible(written_tables)
}
