# Cross-platform sliding-window differential chromatin binding using edgeR
# quasi-likelihood (Rsamtools + GenomicRanges + edgeR). Provides a built-in
# Apple Silicon (darwin-arm64) & peakless broad-mark alternative to csaw.
need("GenomicRanges", "IRanges", "Rsamtools", "edgeR", "ggplot2")

`%||%` <- function(a, b) if (!is.null(a) && nzchar(as.character(a)[1])) a else b

sheet_p <- if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) sample_sheet_path else data_path
if (is.null(sheet_p) || !file.exists(sheet_p)) {
  stop("window_edger requires a sample sheet CSV (SampleID, Condition, bamReads): ", sheet_p, call. = FALSE)
}
sample_sheet <- utils::read.csv(sheet_p, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("SampleID", "Condition", "bamReads") %in% colnames(sample_sheet))) {
  stop("sample sheet missing SampleID, Condition, or bamReads columns", call. = FALSE)
}

sheet_dir <- dirname(normalizePath(sheet_p, mustWork = FALSE))
bams <- vapply(sample_sheet$bamReads, function(p) {
  if (file.exists(p)) return(p)
  alt <- file.path(sheet_dir, p)
  if (file.exists(alt)) return(alt)
  p
}, character(1))
if (any(!file.exists(bams))) {
  stop("missing BAM file(s): ", paste(bams[!file.exists(bams)], collapse = ", "), call. = FALSE)
}
bam_paths <- unname(bams)

hdr <- Rsamtools::scanBamHeader(bam_paths[[1]])[[1]]$targets
if (length(hdr) == 0L) stop("BAM header reports no reference chromosomes", call. = FALSE)
w_width <- max(100L, as.integer(window_width))
w_step <- max(50L, as.integer(window_spacing))

if (w_step >= w_width) {
  windows <- GenomicRanges::tileGenome(seqlengths = hdr, tilewidth = w_width, cut.last.tile.in.chrom = TRUE)
} else {
  chrom_gr <- GenomicRanges::GRanges(seqnames = names(hdr), ranges = IRanges::IRanges(start = 1L, end = as.integer(hdr)))
  windows <- unlist(IRanges::slidingWindows(chrom_gr, width = w_width, step = w_step), use.names = FALSE)
}
GenomeInfoDb::seqlengths(windows) <- hdr[as.character(GenomeInfoDb::seqlevels(windows))]

# Optional blacklist removal if user supplied blacklist_path
if (!is.null(blacklist_path) && nzchar(blacklist_path) && file.exists(blacklist_path)) {
  bl <- rtracklayer::import(blacklist_path)
  windows <- windows[!IRanges::overlapsAny(windows, bl)]
}

if (length(windows) == 0L) stop("0 genomic windows remaining after tiling/blacklist filtering", call. = FALSE)

if (have("GenomicAlignments") && have("SummarizedExperiment")) {
  bfl <- Rsamtools::BamFileList(bam_paths)
  se <- GenomicAlignments::summarizeOverlaps(
    features = windows,
    reads = bfl,
    mode = "Union",
    singleEnd = !isTRUE(paired_end),
    ignore.strand = TRUE
  )
  cnt_mat <- SummarizedExperiment::assay(se, "counts")
} else {
  cnt_mat <- sapply(bam_paths, function(bf) {
    alns <- Rsamtools::scanBam(bf, param = Rsamtools::ScanBamParam(what = c("rname", "pos", "qwidth")))[[1]]
    ok <- !is.na(alns$rname) & !is.na(alns$pos)
    if (!any(ok)) return(integer(length(windows)))
    gr <- GenomicRanges::GRanges(
      seqnames = as.character(alns$rname[ok]),
      ranges = IRanges::IRanges(start = alns$pos[ok], width = ifelse(is.na(alns$qwidth[ok]), 50L, alns$qwidth[ok]))
    )
    GenomicRanges::countOverlaps(windows, gr, ignore.strand = TRUE)
  })
  if (is.null(dim(cnt_mat))) cnt_mat <- matrix(cnt_mat, nrow = length(windows))
}
colnames(cnt_mat) <- sample_sheet$SampleID

# Keep windows with nontrivial signal above background
min_samp <- min(2L, ncol(cnt_mat))
keep_w <- rowSums(cnt_mat >= 3L) >= min_samp | rowSums(cnt_mat) >= max(5L, ncol(cnt_mat))
if (!any(keep_w)) keep_w <- rowSums(cnt_mat) > 0L
windows_f <- windows[keep_w]
cnt_f <- cnt_mat[keep_w, , drop = FALSE]
if (nrow(cnt_f) < 2L) stop("fewer than 2 genomic windows passed read-count filter", call. = FALSE)

cond_vec <- as.character(sample_sheet$Condition)
if (!is.null(contrast) && length(contrast) == 3L) {
  lvl_ctrl <- contrast[[3]]
  lvl_case <- contrast[[2]]
  sub_mask <- cond_vec %in% c(lvl_ctrl, lvl_case)
  cnt_f <- cnt_f[, sub_mask, drop = FALSE]
  cond_vec <- cond_vec[sub_mask]
} else {
  lvls <- sort(unique(cond_vec))
  if (length(lvls) < 2L) stop("window_edger needs at least two conditions", call. = FALSE)
  lvl_ctrl <- lvls[[1]]
  lvl_case <- lvls[[length(lvls)]]
}
group <- stats::relevel(factor(cond_vec), ref = lvl_ctrl)

y <- edgeR::DGEList(counts = cnt_f, group = group)
y <- edgeR::calcNormFactors(y, method = "TMM")
design <- stats::model.matrix(~ group)
y <- edgeR::estimateDisp(y, design)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)
qlf <- edgeR::glmQLFTest(fit, coef = ncol(design))
win_tab <- qlf$table

# Merge adjacent candidate differential windows while keeping background windows separate
merge_gap <- max(w_width, w_step)
cand_mask <- (win_tab$PValue < 0.05) & (abs(win_tab$logFC) >= lfc_threshold)

reg_rows <- list()
if (any(cand_mask)) {
  cand_idx <- which(cand_mask)
  merged_cand <- GenomicRanges::reduce(windows_f[cand_idx], with.revmap = TRUE, min.gapwidth = merge_gap)
  revmap <- S4Vectors::mcols(merged_cand)$revmap
  for (ri in seq_along(merged_cand)) {
    ix <- cand_idx[revmap[[ri]]]
    pvals <- sort(pmax(1e-300, as.numeric(win_tab$PValue[ix])))
    k <- length(pvals)
    simes_p <- min(pvals * k / seq_len(k))
    best_i <- ix[which.min(win_tab$PValue[ix])]
    n_up <- sum(win_tab$logFC[ix] > 0)
    n_dn <- sum(win_tab$logFC[ix] < 0)
    reg_rows[[length(reg_rows) + 1L]] <- data.frame(
      seqnames = as.character(GenomeInfoDb::seqnames(merged_cand)[ri]),
      start = GenomicRanges::start(merged_cand)[ri],
      end = GenomicRanges::end(merged_cand)[ri],
      width = GenomicRanges::width(merged_cand)[ri],
      n_windows = k,
      best_logFC = round(as.numeric(win_tab$logFC[best_i]), 4),
      best_logCPM = round(as.numeric(win_tab$logCPM[best_i]), 4),
      direction = if (n_up > n_dn) "up" else if (n_dn > n_up) "down" else "mixed",
      pvalue = simes_p,
      stringsAsFactors = FALSE
    )
  }
}
bg_idx <- which(!cand_mask)
if (length(bg_idx) > 0L) {
  bg_gr <- windows_f[bg_idx]
  reg_rows[[length(reg_rows) + 1L]] <- data.frame(
    seqnames = as.character(GenomeInfoDb::seqnames(bg_gr)),
    start = GenomicRanges::start(bg_gr),
    end = GenomicRanges::end(bg_gr),
    width = GenomicRanges::width(bg_gr),
    n_windows = 1L,
    best_logFC = round(as.numeric(win_tab$logFC[bg_idx]), 4),
    best_logCPM = round(as.numeric(win_tab$logCPM[bg_idx]), 4),
    direction = ifelse(win_tab$logFC[bg_idx] >= 0, "up", "down"),
    pvalue = pmax(1e-300, as.numeric(win_tab$PValue[bg_idx])),
    stringsAsFactors = FALSE
  )
}
reg_df <- do.call(rbind, reg_rows)
reg_df$FDR <- stats::p.adjust(reg_df$pvalue, method = "BH")
reg_df$significant <- (reg_df$FDR < fdr_threshold) & (abs(reg_df$best_logFC) >= lfc_threshold)
reg_df <- reg_df[order(reg_df$pvalue), , drop = FALSE]

out_dir <- if (!is.null(output_object) && nzchar(output_object)) dirname(output_object) else "."
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
reg_table_path <- file.path(out_dir, "diff_window_edger_regions.tsv")
utils::write.table(reg_df, file = reg_table_path, sep = "\t", quote = FALSE, row.names = FALSE)

p_ma <- ggplot2::ggplot(reg_df, ggplot2::aes(x = best_logCPM, y = best_logFC, color = significant)) +
  ggplot2::geom_point(size = 1.6, alpha = 0.75) +
  ggplot2::scale_color_manual(values = c("FALSE" = "#94A3B8", "TRUE" = "#DC2626")) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::labs(
    x = "Mean log2 CPM",
    y = paste0("log2FC (", lvl_case, " vs ", lvl_ctrl, ")"),
    title = sprintf("Sliding-window edgeR QL (%d bp windows -> %d regions)", w_width, nrow(reg_df))
  )
show_plot(p_ma, "window-edger-ma")

diff_results <- list(
  method = "window_edger",
  contrast = c("Condition", lvl_case, lvl_ctrl),
  window_width = w_width,
  window_spacing = w_step,
  n_windows = nrow(cnt_f),
  n_regions = nrow(reg_df),
  n_tested = nrow(reg_df),
  n_significant = as.integer(sum(reg_df$significant)),
  table = reg_table_path,
  note = "Cross-platform Rsamtools + edgeR QL window engine (csaw alternative for Apple Silicon / peakless broad marks)"
)
analysis_steps <- c(analysis_steps, "window-edger")
cat(sprintf("window_edger: %d windows -> %d regions, %d significant (FDR < %.3g)\n",
            nrow(cnt_f), nrow(reg_df), sum(reg_df$significant), fdr_threshold))
