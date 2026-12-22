#!/usr/bin/env Rscript
# Inspect a chromatin-profiling input and report what it contains: called peaks,
# a DiffBind sample sheet, a count matrix, aligned BAMs, a bigWig, or a saved
# object. Pure downstream — never expects FASTQ. With --output and a sample
# sheet it builds and saves a DiffBind DBA object.

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(f) == 0L) return(getwd())
  normalizePath(dirname(f[[1L]]), winslash = "/", mustWork = FALSE)
}
.sd <- .get_script_dir()
.common_candidates <- c(
  file.path(.sd, "..", "..", "..", "lib", "_common.R"),
  file.path(.sd, "_common.R")
)
.common_path <- .common_candidates[file.exists(.common_candidates)][1L]
if (is.na(.common_path)) stop("Cannot locate _common.R", call. = FALSE)
source(.common_path, local = FALSE)

flags <- parse_flags()
input <- flag_req(flags, "input")
output <- flag_str(flags, "output")

if (!file.exists(input) && !dir.exists(input)) {
  fail("input not found: ", input)
}

detect_kind <- function(path) {
  if (dir.exists(path)) {
    entries <- list.files(path)
    if (any(grepl("[.](bed|narrowPeak|broadPeak)$", entries, ignore.case = TRUE))) return("peaks-dir")
    if (any(grepl("[.]bam$", entries, ignore.case = TRUE))) return("bam-dir")
    if (any(grepl("[.](bw|bigWig)$", entries, ignore.case = TRUE))) return("bigwig-dir")
    return("unknown-directory")
  }
  lower <- tolower(path)
  if (endsWith(lower, ".rds")) return("saved-object")
  if (endsWith(lower, ".narrowpeak")) return("narrowpeak")
  if (endsWith(lower, ".broadpeak")) return("broadpeak")
  if (endsWith(lower, ".bed")) return("bed")
  if (endsWith(lower, ".bam")) return("bam-file")
  if (endsWith(lower, ".bw") || endsWith(lower, ".bigwig")) return("bigwig")
  if (endsWith(lower, ".gtf") || endsWith(lower, ".gff") || endsWith(lower, ".gff3")) return("annotation")
  if (endsWith(lower, ".csv") || endsWith(lower, ".tsv") || endsWith(lower, ".txt")) {
    header <- tolower(readLines(path, n = 1L, warn = FALSE))
    if (length(header) > 0L && grepl("sampleid", header[[1L]]) &&
        (grepl("peaks", header[[1L]]) || grepl("bamreads", header[[1L]]))) {
      return("sample-sheet")
    }
    return("count-table")
  }
  "unknown-file"
}

kind <- detect_kind(input)
info("input kind: ", kind)
require_bioc("GenomicRanges")
require_bioc("rtracklayer")

shape <- list()
samples <- character(0)
candidate <- character(0)
written <- NULL

if (kind %in% c("peaks-dir", "narrowpeak", "broadpeak", "bed")) {
  files <- if (kind == "peaks-dir") {
    sort(list.files(input, pattern = "[.](bed|narrowPeak|broadPeak)$", full.names = TRUE, ignore.case = TRUE))
  } else {
    input
  }
  per_sample <- lapply(files, function(path) {
    peaks <- import_peaks(path)
    list(
      sample = tools::file_path_sans_ext(basename(path)),
      peaks = length(peaks),
      median_width = if (length(peaks) > 0L) as.integer(stats::median(GenomicRanges::width(peaks))) else NA_integer_
    )
  })
  samples <- vapply(per_sample, function(entry) entry$sample, character(1))
  shape <- list(n_samples = length(files), per_sample = per_sample)
  candidate <- c("qc", "consensus", "count", "annotate", "motif", "super_enhancer")
} else if (kind == "sample-sheet") {
  sheet <- utils::read.csv(input, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  samples <- if ("SampleID" %in% colnames(sheet)) as.character(sheet$SampleID) else character(0)
  conditions <- if ("Condition" %in% colnames(sheet)) unique(as.character(sheet$Condition)) else character(0)
  shape <- list(
    n_samples = nrow(sheet),
    columns = chr(colnames(sheet)),
    conditions = chr(conditions),
    has_bam = "bamReads" %in% colnames(sheet),
    has_control = "bamControl" %in% colnames(sheet)
  )
  candidate <- c("qc", "consensus", "count", "diff", "annotate")
  if (!is.null(output) && nzchar(output)) {
    require_diffbind()
    sheet_dir <- dirname(normalizePath(input, mustWork = FALSE))
    for (col in intersect(c("Peaks", "bamReads", "bamControl"), colnames(sheet))) {
      sheet[[col]] <- vapply(as.character(sheet[[col]]), function(p) {
        if (!nzchar(p) || file.exists(p)) return(p)
        alt <- file.path(sheet_dir, p)
        if (file.exists(alt)) alt else p
      }, character(1))
    }
    dba <- DiffBind::dba(sampleSheet = sheet)
    write_object(dba, output)
    written <- output
    shape$n_peaks <- nrow(dba$binding)
  }
} else if (kind == "count-table") {
  counts <- read_count_table(input)
  samples <- colnames(counts)
  shape <- list(
    n_peaks = nrow(counts),
    n_samples = ncol(counts),
    library_sizes = as.list(colSums(counts))
  )
  candidate <- c("visualize", "diff")
} else if (kind %in% c("bam-dir", "bam-file")) {
  files <- if (kind == "bam-dir") sort(list.files(input, pattern = "[.]bam$", full.names = TRUE, ignore.case = TRUE)) else input
  samples <- tools::file_path_sans_ext(basename(files))
  indexed <- vapply(files, function(path) {
    file.exists(paste0(path, ".bai")) || file.exists(sub("[.]bam$", ".bai", path, ignore.case = TRUE))
  }, logical(1))
  shape <- list(n_bam = length(files), indexed = as.list(indexed))
  candidate <- c("qc", "count", "diff")
} else if (kind %in% c("bigwig", "bigwig-dir")) {
  shape <- list(note = "bigWig coverage track; not directly consumed by peak-based tools (use called peaks/BAMs here or external deepTools/IGV for bigWig profiles)")
  candidate <- character(0)
} else if (kind == "saved-object") {
  object <- read_object(input)
  shape <- list(class = chr(class(object)))
  if (inherits(object, "DBA")) candidate <- c("diff", "annotate")
  else if (inherits(object, "GRanges")) candidate <- c("annotate", "count", "motif", "super_enhancer")
} else if (kind == "annotation") {
  shape <- list(note = "GTF/GFF3 for building a TxDb (annotation input, not peaks)")
  candidate <- c("annotate")
} else {
  fail("unsupported --input; expected peaks (BED/narrowPeak/broadPeak), a DiffBind ",
       "sample sheet CSV, a count table, BAM, bigWig, or a saved .rds")
}

emit(list(
  input = input,
  kind = kind,
  output = written,
  samples = chr(samples),
  shape = shape,
  candidate_steps = chr(candidate),
  notes = chr(c(
    "pure downstream: alignment and peak calling belong to nf-core/chipseq, nf-core/workflows/cutandrun (or lightweight local/workflows/cutandrun), or nf-core/seacr/callpeak",
    if (kind == "sample-sheet" && !isTRUE(shape$has_bam))
      "no bamReads column: counting and FRiP need BAM paths",
    if (kind %in% c("bam-dir", "bam-file") && any(!unlist(shape$indexed)))
      "some BAMs lack a .bai index; counting and FRiP need indexed BAM"
  ))
))
