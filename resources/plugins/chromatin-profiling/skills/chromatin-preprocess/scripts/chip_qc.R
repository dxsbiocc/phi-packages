#!/usr/bin/env Rscript
# Compute per-sample ChIP/CUT&Tag quality metrics: FRiP (fraction of reads in
# peaks), replicate reproducibility (pairwise peak-overlap fraction), and
# optional ENCODE blacklist filtering.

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
bam_paths <- bams$bam_paths
bam_names <- bams$sample_names
analysis_steps <- c(analysis_steps, "load-bam")

# Blacklist filtering BEFORE FRiP and replicate overlap so artifacts do not inflate QC metrics
bl <- filter_blacklist(peak_list = peak_list, blacklist_path = blacklist_path, genome = genome)
peak_list <- bl$peak_list
blacklist_removed <- bl$blacklist_removed
analysis_steps <- c(analysis_steps, "blacklist-filter")

# FRiP (fraction of reads in peaks)
single_end <- !isTRUE(paired_end)
frip <- lapply(seq_along(bam_paths), function(i) {
  bam <- bam_paths[[i]]
  name <- if (!is.null(bam_names) && i <= length(bam_names)) bam_names[[i]] else tools::file_path_sans_ext(basename(bam))
  peaks <- peak_list[[name]]
  if (is.null(peaks) && i <= length(peak_list)) peaks <- peak_list[[i]]
  if (is.null(peaks)) {
    return(list(sample = name, total_reads = NA_integer_, reads_in_peaks = NA_integer_,
                frip = NA_real_, note = "no matching peak set"))
  }
  count_flag <- if (isTRUE(paired_end)) {
    Rsamtools::scanBamFlag(
      isUnmappedQuery = FALSE, hasUnmappedMate = FALSE,
      isFirstMateRead = TRUE, isSecondaryAlignment = FALSE,
      isSupplementaryAlignment = FALSE
    )
  } else {
    Rsamtools::scanBamFlag(
      isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE,
      isSupplementaryAlignment = FALSE
    )
  }
  total <- Rsamtools::countBam(bam, param = Rsamtools::ScanBamParam(flag = count_flag))$records
  if (length(peaks) == 0L || total == 0L) {
    in_peaks <- 0L
  } else {
    bam_targets <- tryCatch(names(Rsamtools::scanBamHeader(bam)[[1L]]$targets), error = function(e) character(0))
    peaks_for_frip <- if (length(bam_targets) > 0L) harmonize_seqlevels(peaks, bam_targets) else peaks
    overlaps <- GenomicAlignments::summarizeOverlaps(
      peaks_for_frip, Rsamtools::BamFile(bam), mode = "Union",
      singleEnd = single_end, ignore.strand = TRUE, inter.feature = FALSE
    )
    in_peaks <- sum(SummarizedExperiment::assay(overlaps))
  }
  list(
    sample = name,
    total_reads = as.integer(total),
    reads_in_peaks = as.integer(in_peaks),
    frip = if (total > 0L) round(min(1, in_peaks / total), 4) else 0
  )
})
qc_metrics <- list(frip = frip)
analysis_steps <- c(analysis_steps, "qc-frip")

# Replicate reproducibility (pairwise peak-overlap fraction proxy)
if (!is.null(peak_list) && length(peak_list) >= 2L) {
  samples <- names(peak_list)
  n <- length(samples)
  overlap <- matrix(0, n, n, dimnames = list(samples, samples))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) {
        overlap[i, j] <- 1
        next
      }
      a <- peak_list[[i]]
      overlap[i, j] <- round(sum(IRanges::overlapsAny(a, peak_list[[j]], ignore.strand = TRUE)) / max(1L, length(a)), 4)
    }
  }
  reproducibility <- list(overlap_fraction = overlap)
  if (!is.null(sample_sheet) && "Condition" %in% colnames(sample_sheet)) {
    pairs <- list()
    for (condition in unique(sample_sheet$Condition)) {
      members <- intersect(sample_sheet$SampleID[sample_sheet$Condition == condition], samples)
      if (length(members) >= 2L) {
        for (k in seq_len(length(members) - 1L)) {
          for (l in (k + 1L):length(members)) {
            pairs <- c(pairs, list(list(
              condition = condition,
              a = members[[k]],
              b = members[[l]],
              overlap_fraction = overlap[members[[k]], members[[l]]]
            )))
          }
        }
      }
    }
    reproducibility$replicate_pairs <- pairs
  }
  qc_metrics$reproducibility <- reproducibility
}
analysis_steps <- c(analysis_steps, "qc-reproducibility")

# Optional FRiP barplot when figures_dir is requested
if (!is.null(figures_dir) && nzchar(figures_dir) && have("ggplot2") && length(frip) > 0L) {
  frip_df <- data.frame(
    sample = vapply(frip, function(x) as.character(x$sample), character(1)),
    frip_pct = vapply(frip, function(x) if (is.na(x$frip)) NA_real_ else 100 * as.numeric(x$frip), numeric(1)),
    stringsAsFactors = FALSE
  )
  frip_df <- frip_df[!is.na(frip_df$frip_pct), , drop = FALSE]
  if (nrow(frip_df) > 0L) {
    frip_df$sample <- factor(frip_df$sample, levels = unique(frip_df$sample))
    p_frip <- ggplot2::ggplot(frip_df, ggplot2::aes(x = sample, y = frip_pct)) +
      ggplot2::geom_col(fill = "#2563EB", width = 0.65) +
      ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "#DC2626") +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)) +
      ggplot2::labs(
        title = "Per-sample FRiP (% reads in peaks)",
        subtitle = "Dashed line: 1% ENCODE TF ChIP-seq guideline (CUT&Tag/CUT&RUN typically higher)",
        x = NULL,
        y = "FRiP (%)"
      )
    frip_fig <- show_plot(p_frip, "frip-barplot", figures_dir = figures_dir)
    if (!is.null(frip_fig)) figure_paths[["frip-barplot"]] <- frip_fig
  }
}

tool_output <- NULL
if (!is.null(output_object) && nzchar(output_object)) {
  # Save blacklist-filtered peak_list when blacklist was applied (avoid saving unfiltered DBA)
  obj_to_save <- if (!is.null(blacklist_removed) || is.null(dba_object)) peak_list else dba_object
  write_object(obj_to_save, output_object)
  tool_output <- output_object
}
sink()

peaks_summary <- lapply(names(peak_list), function(name) {
  peaks <- peak_list[[name]]
  list(
    sample = name,
    n_peaks = length(peaks),
    median_width = if (length(peaks) > 0L) as.integer(stats::median(GenomicRanges::width(peaks))) else NA_integer_
  )
})

warnings <- character(0)
if (length(peak_list) < 2L) {
  warnings <- c(warnings, "fewer than two peak sets; replicate reproducibility not computed")
}
if (!is.null(qc_metrics$frip)) {
  unavailable <- vapply(qc_metrics$frip, function(e) is.na(e$frip), logical(1))
  if (any(unavailable)) warnings <- c(warnings, "some samples had no matching peak set for FRiP")
}
warnings <- c(warnings, "IDR is the formal reproducibility test and is not bundled in this R environment. Pairwise peak overlap fraction is a transparent proxy.")

emit(list(
  input = data_path,
  output = tool_output,
  samples = chr(names(peak_list)),
  peaks = peaks_summary,
  frip = qc_metrics$frip,
  reproducibility = qc_metrics$reproducibility,
  blacklist_removed = blacklist_removed,
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps),
  warnings = chr(warnings)
))
