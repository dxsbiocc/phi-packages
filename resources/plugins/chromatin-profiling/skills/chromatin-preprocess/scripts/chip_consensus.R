#!/usr/bin/env Rscript
# Build a reproducible consensus peakset from called peaks (blacklist-filtered),
# with an UpSet overlap plot. --output saves the consensus GRanges as RDS and
# writes consensus.bed + occupancy.csv beside it.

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
sample_sheet_path <- resolve_sample_sheet_path(data_path, flag_str(flags, "sample_sheet"))
blacklist_path <- flag_str(flags, "blacklist")
genome <- flag_str(flags, "genome")
min_occupancy <- flag_int(flags, "min_occupancy", 2L)
seed <- flag_int(flags, "seed", 42L)

init_chip_runtime(seed)
need("GenomicRanges", "IRanges", "rtracklayer")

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

bl <- filter_blacklist(peak_list = peak_list, blacklist_path = blacklist_path, genome = genome)
peak_list <- bl$peak_list
blacklist_removed <- bl$blacklist_removed
analysis_steps <- c(analysis_steps, "blacklist-filter")

cons <- build_consensus_peaks(peak_list, min_occupancy = min_occupancy)
consensus_peaks <- cons$consensus_peaks
occupancy_matrix <- cons$occupancy_matrix
analysis_steps <- c(analysis_steps, "consensus")

upset_fig <- plot_peak_upset(occupancy_matrix = occupancy_matrix, figures_dir = figures_dir)
if (!is.null(upset_fig)) figure_paths[["peak-upset"]] <- upset_fig
analysis_steps <- c(analysis_steps, "upset")

tool_output <- NULL
written_tables <- character(0)
if (!is.null(output_object) && nzchar(output_object)) {
  written_tables <- save_chip_outputs(
    output_object = output_object,
    dba_object = dba_object,
    consensus_peaks = consensus_peaks,
    occupancy_matrix = occupancy_matrix
  )
  tool_output <- output_object
  analysis_steps <- c(analysis_steps, "save")
}
sink()

totals <- colSums(occupancy_matrix)
per_sample <- lapply(names(totals), function(name) {
  list(sample = name, n_occupied = as.integer(totals[[name]]))
})

emit(list(
  input = data_path,
  output = tool_output,
  n_samples = length(peak_list),
  n_consensus = length(consensus_peaks),
  min_occupancy = min_occupancy,
  occupancy_per_sample = per_sample,
  blacklist_removed = blacklist_removed,
  tables = chr(written_tables),
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps)
))
