#!/usr/bin/env Rscript
# Exploratory visualization of a peak x sample count matrix: sample PCA on
# log2-normalized counts and peak-overlap UpSet plot. Entry point is either a
# count table (--counts or .csv/.tsv input) or peaks + indexed BAMs.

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
count_path <- flag_str(flags, "counts")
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
need("ggplot2")

analysis_steps <- c("setup")
figure_paths <- list()
sample_sheet <- NULL
dba_object <- NULL
consensus_peaks <- NULL
occupancy_matrix <- NULL

count_input <- (!is.null(count_path) && nzchar(count_path)) ||
  (is.null(sample_sheet_path) &&
    grepl("\\.(csv|tsv|txt)$", data_path, ignore.case = TRUE) &&
    file.exists(data_path))

sink(stderr())
if (count_input) {
  cpath <- if (!is.null(count_path) && nzchar(count_path)) count_path else data_path
  count_matrix <- read_count_table(cpath)
  if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path) && file.exists(sample_sheet_path)) {
    sample_sheet <- utils::read.csv(sample_sheet_path, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  }
  analysis_steps <- c(analysis_steps, "load-counts")
} else {
  need("GenomicRanges", "GenomicAlignments", "Rsamtools", "rtracklayer", "IRanges", "SummarizedExperiment")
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
}

nrm <- normalize_count_matrix(
  count_matrix = count_matrix,
  normalize_method = normalize_method,
  consensus_peaks = consensus_peaks,
  dba_object = dba_object
)
normalized_counts <- nrm$normalized_counts
dba_object <- nrm$dba_object
analysis_steps <- c(analysis_steps, "normalize")

# Sample PCA on log2-normalized counts
if (ncol(normalized_counts) < 2L) {
  fail("PCA requires at least 2 samples; got ", ncol(normalized_counts))
}
log_counts <- log2(pmax(normalized_counts, 0) + 1)
row_vars <- apply(log_counts, 1, stats::var)
keep <- !is.na(row_vars) & is.finite(row_vars) & (row_vars > 0)
if (sum(keep) == 0L) {
  fail("all peaks have zero variance across samples; PCA cannot be computed")
}
pca <- stats::prcomp(t(log_counts[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
variance <- round(summary(pca)$importance[2, ], 4)

scores <- as.data.frame(pca$x)
if (!"PC2" %in% colnames(scores)) {
  scores$PC2 <- 0
}
scores$sample <- rownames(scores)
if (!is.null(sample_sheet) && all(c("SampleID", "Condition") %in% colnames(sample_sheet))) {
  mapped <- sample_sheet$Condition[match(scores$sample, sample_sheet$SampleID)]
  scores$condition <- ifelse(is.na(mapped), "unknown", mapped)
} else {
  scores$condition <- "all"
}
pca_result <- list(scores = pca$x, variance_explained = I(unname(as.numeric(variance))), n_peaks = as.integer(sum(keep)))

axis_label <- function(i) {
  v <- if (i <= length(variance)) 100 * variance[[i]] else 0
  sprintf("PC%d (%.1f%%)", i, v)
}
p_pca <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, colour = condition)) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(ggplot2::aes(label = sample), vjust = -0.9, size = 3, check_overlap = TRUE) +
  ggplot2::labs(
    title = "Sample PCA (log-normalized counts)",
    x = axis_label(1),
    y = axis_label(2),
    colour = "Condition"
  ) +
  ggplot2::theme_minimal()
pca_fig <- show_plot(p_pca, "sample-pca", figures_dir = figures_dir)
if (!is.null(pca_fig)) figure_paths[["sample-pca"]] <- pca_fig
analysis_steps <- c(analysis_steps, "pca")

# Peak overlap UpSet plot (when occupancy matrix exists)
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
    count_matrix = count_matrix,
    normalized_counts = normalized_counts,
    occupancy_matrix = occupancy_matrix
  )
  tool_output <- output_object
  analysis_steps <- c(analysis_steps, "save")
}
sink()

pca_out <- list(
  variance_explained = pca_result$variance_explained,
  n_peaks = pca_result$n_peaks,
  scores = scores
)

emit(list(
  input = data_path,
  output = tool_output,
  n_peaks = nrow(count_matrix),
  n_samples = ncol(count_matrix),
  samples = chr(colnames(count_matrix)),
  normalize_method = normalize_method,
  pca = pca_out,
  tables = chr(written_tables),
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps)
))
