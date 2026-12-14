#!/usr/bin/env Rscript
# Count reads in a consensus peakset across samples (summarizeOverlaps, Union
# mode) and normalize for library size (CPM or RPKM). --output saves the counted
# DBA object / consensus GRanges and writes counts.csv + normalized_counts.csv.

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
data_path <- flag_req(flags, "input")
output_object <- flag_str(flags, "output")
figures_dir <- flag_str(flags, "figures_dir")
peak_paths <- flag_vec(flags, "peaks")
bam_paths_arg <- flag_vec(flags, "bam")
bam_dir <- flag_str(flags, "bam_dir")
sample_sheet_path <- resolve_sample_sheet_path(data_path, flag_str(flags, "sample_sheet"))
paired_end <- flag_bool(flags, "paired_end", FALSE)
blacklist_path <- flag_str(flags, "blacklist")
genome <- flag_str(flags, "genome")
min_occupancy <- flag_int(flags, "min_occupancy", 2L)
normalize_method <- flag_str(flags, "normalize_method", "libsize")
seed <- flag_int(flags, "seed", 42L)

init_chip_runtime(seed)
need("GenomicRanges", "GenomicAlignments", "Rsamtools", "rtracklayer", "IRanges", "SummarizedExperiment")

analysis_steps <- c("setup")
figure_paths <- list()
sample_sheet <- NULL
dba_object <- NULL

sink(stderr())
if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) {
  ss <- load_sample_sheet(data_path, sample_sheet_path, build_dba = have("DiffBind"))
  sample_sheet <- ss$sample_sheet
  dba_object <- ss$dba_object
  sample_sheet_path <- ss$sample_sheet_path
  analysis_steps <- c(analysis_steps, "load-sample-sheet")
}

peak_list <- load_peaks(data_path, peak_paths, sample_sheet, sample_sheet_path)
analysis_steps <- c(analysis_steps, "load-peaks")

bams <- load_bams(data_path, bam_paths_arg, bam_dir, sample_sheet, sample_sheet_path)
analysis_steps <- c(analysis_steps, "load-bam")

bl <- filter_blacklist(peak_list = peak_list, blacklist_path = blacklist_path, genome = genome)
peak_list <- bl$peak_list
analysis_steps <- c(analysis_steps, "blacklist-filter")

cons <- build_consensus_peaks(peak_list, min_occupancy = min_occupancy)
consensus_peaks <- cons$consensus_peaks
occupancy_matrix <- cons$occupancy_matrix
analysis_steps <- c(analysis_steps, "consensus")

cnt <- count_consensus_reads(
  consensus_peaks = consensus_peaks,
  bam_files = bams$bam_files,
  bam_paths = bams$bam_paths,
  paired_end = paired_end,
  dba_object = dba_object,
  sample_names = bams$sample_names
)
count_matrix <- cnt$count_matrix
dba_object <- cnt$dba_object
analysis_steps <- c(analysis_steps, "count")

nrm <- normalize_count_matrix(
  count_matrix = count_matrix,
  normalize_method = normalize_method,
  consensus_peaks = consensus_peaks,
  dba_object = dba_object
)
normalized_counts <- nrm$normalized_counts
dba_object <- nrm$dba_object
analysis_steps <- c(analysis_steps, "normalize")

tool_output <- NULL
if (!is.null(output_object) && nzchar(output_object)) {
  save_chip_outputs(
    output_object = output_object,
    dba_object = dba_object,
    consensus_peaks = consensus_peaks,
    count_matrix = count_matrix,
    normalized_counts = normalized_counts,
    occupancy_matrix = occupancy_matrix
  )
  tool_output <- output_object
  analysis_steps <- c(analysis_steps, "save")
}
sink()

totals <- colSums(count_matrix)
library_sizes <- lapply(names(totals), function(name) {
  list(sample = name, total_reads = as.integer(totals[[name]]))
})

emit(list(
  input = data_path,
  output = tool_output,
  n_peaks = nrow(count_matrix),
  n_samples = ncol(count_matrix),
  samples = chr(colnames(count_matrix)),
  library_sizes = library_sizes,
  normalize_method = normalize_method,
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps)
))
