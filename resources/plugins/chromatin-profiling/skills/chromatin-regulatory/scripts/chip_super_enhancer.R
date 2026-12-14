#!/usr/bin/env Rscript
# ROSE super-enhancer stitching & tangent inflection (`chip_super_enhancer`):
# Optionally excludes promoter peaks within TSS +/- tss_exclude_bp, stitches
# constituent enhancer peaks within stitch_distance (default 12,500 bp), ranks
# summed signal ascending, and identifies the exact tangent inflection point
# (slope = 1 on normalized [0,1] x [0,1] curve) separating SE vs TE.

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
se_output <- flag_str(flags, "se_output", "super_enhancers.tsv")
figures_dir <- flag_str(flags, "figures_dir")
stitch_distance <- flag_int(flags, "stitch_distance", 12500L)
tss_exclude_bp <- flag_int(flags, "tss_exclude_bp", 2500L)
tss_bed <- flag_str(flags, "tss_bed")
gtf_path <- flag_str(flags, "gtf")
txdb_path <- flag_str(flags, "txdb")
se_signal_col <- flag_str(flags, "signal_col")
seed <- flag_int(flags, "seed", 42L)

init_chip_runtime(seed)
need("GenomicRanges", "rtracklayer", "ggplot2")

analysis_steps <- c("setup")
analysis_notes <- character(0)
figure_paths <- list()

sink(stderr())
if (grepl("[.]rds$", data_path, ignore.case = TRUE)) {
  obj <- read_object(data_path)
  if (inherits(obj, "GRanges")) {
    peaks_gr <- obj
    sample_name <- tools::file_path_sans_ext(basename(data_path))
  } else if (inherits(obj, "GRangesList") && length(obj) >= 1L) {
    peaks_gr <- obj[[1L]]
    sample_name <- names(obj)[[1L]] %||% tools::file_path_sans_ext(basename(data_path))
  } else {
    fail("RDS input for super-enhancer must be a GRanges or non-empty GRangesList")
  }
  analysis_steps <- c(analysis_steps, "load-peaks")
} else {
  peak_list <- load_peaks(data_path)
  analysis_steps <- c(analysis_steps, "load-peaks")
  peaks_gr <- peak_list[[1L]]
  sample_name <- names(peak_list)[[1L]]
}
if (length(peaks_gr) < 3L) {
  fail(sprintf("super-enhancer needs >= 3 peaks; '%s' has %d", sample_name, length(peaks_gr)))
}

# Resolve per-constituent signal column (explicit signal_col -> signalValue -> score -> width)
mcols_names <- colnames(GenomicRanges::mcols(peaks_gr))
sig_vec <- NULL
if (!is.null(se_signal_col) && nzchar(se_signal_col) && se_signal_col %in% mcols_names) {
  sig_vec <- suppressWarnings(as.numeric(GenomicRanges::mcols(peaks_gr)[[se_signal_col]]))
} else if ("signalValue" %in% mcols_names) {
  sig_vec <- suppressWarnings(as.numeric(GenomicRanges::mcols(peaks_gr)$signalValue))
} else if ("score" %in% mcols_names) {
  sig_vec <- suppressWarnings(as.numeric(GenomicRanges::mcols(peaks_gr)$score))
}
if (is.null(sig_vec) || all(is.na(sig_vec))) {
  analysis_notes <- c(analysis_notes, "super-enhancer: no numeric signalValue/score column; using peak width weighting")
  sig_vec <- as.numeric(GenomicRanges::width(peaks_gr))
}
sig_vec[is.na(sig_vec) | sig_vec < 0] <- 0
GenomicRanges::mcols(peaks_gr)$constituent_signal <- sig_vec

# Optional TSS promoter exclusion
n_excluded_tss <- 0L
has_tss_ref <- (!is.null(tss_bed) && nzchar(tss_bed)) ||
  (!is.null(txdb_path) && nzchar(txdb_path)) ||
  (!is.null(gtf_path) && nzchar(gtf_path))
if (!has_tss_ref || tss_exclude_bp <= 0L) {
  analysis_notes <- c(
    analysis_notes,
    "super-enhancer: no --gtf/--txdb/--tss_bed (or tss_exclude_bp <= 0); promoter TSS exclusion skipped"
  )
} else if (!is.null(tss_bed) && nzchar(tss_bed)) {
  if (!file.exists(tss_bed)) fail("tss_bed file not found: ", tss_bed)
  tss_gr <- rtracklayer::import(tss_bed)
  tss_win <- suppressWarnings(GenomicRanges::promoters(tss_gr, upstream = tss_exclude_bp, downstream = tss_exclude_bp))
  tss_win <- harmonize_seqlevels(tss_win, GenomeInfoDb::seqlevels(peaks_gr))
  keep_idx <- which(GenomicRanges::countOverlaps(peaks_gr, tss_win, ignore.strand = TRUE) == 0L)
  n_excluded_tss <- as.integer(length(peaks_gr) - length(keep_idx))
  peaks_gr <- peaks_gr[keep_idx]
} else {
  if (!is.null(txdb_path) && nzchar(txdb_path)) {
    if (!file.exists(txdb_path)) fail("TxDb file not found: ", txdb_path)
    txdb <- AnnotationDbi::loadDb(txdb_path)
  } else {
    if (!file.exists(gtf_path)) fail("GTF/GFF3 file not found: ", gtf_path)
    txdb <- if (have("txdbmaker")) {
      txdbmaker::makeTxDbFromGFF(gtf_path)
    } else {
      GenomicFeatures::makeTxDbFromGFF(gtf_path)
    }
  }
  genes_gr <- GenomicFeatures::genes(txdb)
  tss_win <- suppressWarnings(GenomicRanges::promoters(genes_gr, upstream = tss_exclude_bp, downstream = tss_exclude_bp))
  tss_win <- harmonize_seqlevels(tss_win, GenomeInfoDb::seqlevels(peaks_gr))
  keep_idx <- which(GenomicRanges::countOverlaps(peaks_gr, tss_win, ignore.strand = TRUE) == 0L)
  n_excluded_tss <- as.integer(length(peaks_gr) - length(keep_idx))
  peaks_gr <- peaks_gr[keep_idx]
}

if (length(peaks_gr) < 3L) {
  fail("fewer than 3 non-TSS constituent enhancers remained after filtering")
}

# ROSE stitching: merge enhancers within stitch_distance
stitched_gr <- GenomicRanges::reduce(peaks_gr, min.gapwidth = as.integer(stitch_distance) + 1L, ignore.strand = TRUE)
hits <- GenomicRanges::findOverlaps(stitched_gr, peaks_gr, ignore.strand = TRUE)
st_idx <- S4Vectors::queryHits(hits)
pk_idx <- S4Vectors::subjectHits(hits)

n_const <- integer(length(stitched_gr))
agg_sig <- numeric(length(stitched_gr))
sig_vals <- GenomicRanges::mcols(peaks_gr)$constituent_signal
for (k in seq_along(st_idx)) {
  s_i <- st_idx[[k]]
  n_const[[s_i]] <- n_const[[s_i]] + 1L
  agg_sig[[s_i]] <- agg_sig[[s_i]] + sig_vals[[pk_idx[[k]]]]
}

ord_asc <- order(agg_sig, decreasing = FALSE)
stitched_sorted <- stitched_gr[ord_asc]
sig_sorted <- agg_sig[ord_asc]
const_sorted <- n_const[ord_asc]
n_dom <- length(sig_sorted)

min_sig <- min(sig_sorted)
max_sig <- max(sig_sorted)
sig_range <- max_sig - min_sig
if (n_dom <= 1L || sig_range <= 0) {
  cut_idx <- n_dom
  cutoff_signal <- max_sig
  is_se <- rep(FALSE, n_dom)
} else {
  x_norm <- (seq_len(n_dom) - 1) / (n_dom - 1)
  y_norm <- (sig_sorted - min_sig) / sig_range
  cut_idx <- which.max(x_norm - y_norm)
  cutoff_signal <- sig_sorted[[cut_idx]]
  is_se <- sig_sorted > cutoff_signal
  if (!any(is_se) && n_dom >= 1L) is_se[[n_dom]] <- TRUE
}

se_df <- data.frame(
  domain_id = sprintf("%s_SE_%04d", sample_name, rev(seq_len(n_dom))),
  chrom = as.character(GenomicRanges::seqnames(stitched_sorted)),
  start = as.integer(GenomicRanges::start(stitched_sorted)),
  end = as.integer(GenomicRanges::end(stitched_sorted)),
  width_bp = as.integer(GenomicRanges::width(stitched_sorted)),
  n_constituents = const_sorted,
  signal = round(sig_sorted, 4),
  rank_asc = seq_len(n_dom),
  rank_desc = rev(seq_len(n_dom)),
  class = ifelse(is_se, "SE", "TE"),
  stringsAsFactors = FALSE
)
se_df <- se_df[order(se_df$rank_desc), , drop = FALSE]

out_dir <- dirname(normalizePath(se_output, mustWork = FALSE))
if (nzchar(out_dir) && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.table(se_df, file = se_output, sep = "\t", quote = FALSE, row.names = FALSE)

se_only_bed <- sub("[.][^.]*$", ".bed", se_output)
if (identical(se_only_bed, se_output)) se_only_bed <- paste0(se_output, ".bed")
se_sub <- se_df[se_df$class == "SE", , drop = FALSE]
bed_df <- data.frame(
  chrom = se_sub$chrom,
  start = pmax(0L, se_sub$start - 1L),
  end = se_sub$end,
  name = se_sub$domain_id,
  score = round(se_sub$signal, 2),
  stringsAsFactors = FALSE
)
utils::write.table(bed_df, file = se_only_bed, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

plot_df <- data.frame(
  rank = seq_len(n_dom),
  signal = sig_sorted,
  class = ifelse(is_se, "Super-Enhancer (SE)", "Typical Enhancer (TE)")
)
p_rose <- ggplot2::ggplot(plot_df, ggplot2::aes(x = rank, y = signal, color = class)) +
  ggplot2::geom_point(size = 1.6, alpha = 0.85) +
  ggplot2::geom_hline(yintercept = cutoff_signal, linetype = "dashed", color = "#334155") +
  ggplot2::geom_vline(xintercept = cut_idx, linetype = "dotted", color = "#64748b") +
  ggplot2::scale_color_manual(values = c("Super-Enhancer (SE)" = "#e11d48", "Typical Enhancer (TE)" = "#64748b")) +
  ggplot2::theme_minimal() +
  ggplot2::labs(
    title = sprintf("ROSE super-enhancers (%s): %d SE / %d TE", sample_name, sum(is_se), sum(!is_se)),
    x = "Enhancer rank (ascending)",
    y = "Stitched enhancer signal",
    color = NULL
  )
rose_fig <- show_plot(p_rose, "super-enhancer-hockeystick", figures_dir = figures_dir, width = 6.8, height = 4.6)
if (!is.null(rose_fig)) figure_paths[["super-enhancer-hockeystick"]] <- rose_fig
analysis_steps <- c(analysis_steps, "super-enhancer")
sink()

emit(list(
  input = data_path,
  tables = chr(se_output),
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  notes = chr(analysis_notes),
  steps = chr(analysis_steps),
  sample = sample_name,
  n_constituent_peaks = as.integer(length(peaks_gr)),
  n_excluded_tss = n_excluded_tss,
  n_stitched_domains = as.integer(n_dom),
  n_super_enhancers = as.integer(sum(is_se)),
  n_typical_enhancers = as.integer(sum(!is_se)),
  stitch_distance_bp = as.integer(stitch_distance),
  signal_cutoff = round(cutoff_signal, 4),
  output_table = se_output,
  output_bed = se_only_bed,
  top_super_enhancers = utils::head(se_sub, 15L)
))
