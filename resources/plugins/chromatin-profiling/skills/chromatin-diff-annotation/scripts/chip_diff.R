#!/usr/bin/env Rscript
# Differential chromatin binding across conditions:
#   --method deseq2       DiffBind + DESeq2 on consensus peaks (TF / narrow marks / CUT&Tag)
#   --method edger        DiffBind + edgeR on consensus peaks (sensitive with few replicates)
#   --method csaw         csaw sliding-window QL analysis for broad marks (linux-x64 / darwin-x64)
#   --method window_edger Cross-platform Rsamtools + GenomicRanges + edgeR QL sliding windows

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
method <- flag_str(flags, "method", "deseq2")
sample_sheet_path <- resolve_sample_sheet_path(data_path, flag_str(flags, "sample_sheet"))
peak_paths <- flag_vec(flags, "peaks")
bam_paths_arg <- flag_vec(flags, "bam")
bam_dir <- flag_str(flags, "bam_dir")
paired_end <- flag_bool(flags, "paired_end", FALSE)
blacklist_path <- flag_str(flags, "blacklist")
genome <- flag_str(flags, "genome")
min_occupancy <- flag_int(flags, "min_occupancy", 2L)
contrast <- flag_vec(flags, "contrast")
min_members <- flag_int(flags, "min_members", 2L)
fdr_threshold <- flag_num(flags, "fdr", 0.05)
lfc_threshold <- flag_num(flags, "lfc", 0)
top_n <- flag_int(flags, "top_n", 20L)
csaw_width <- flag_int(flags, "csaw_width", 150L)
csaw_spacing <- flag_int(flags, "csaw_spacing", 50L)
csaw_filter <- flag_str(flags, "csaw_filter", "global")
fragment_size <- flag_int(flags, "fragment_size", 200L)
window_width <- flag_int(flags, "window_width", 2000L)
window_spacing <- flag_int(flags, "window_spacing", 2000L)
seed <- flag_int(flags, "seed", 42L)

if (!method %in% c("deseq2", "edger", "csaw", "window_edger")) {
  fail(paste0("unknown --method '", method, "'; expected deseq2, edger, csaw, or window_edger"))
}
if (length(contrast) > 0L && length(contrast) != 3L) {
  fail("--contrast requires 3 values: column treated control")
}

init_chip_runtime(seed)
analysis_steps <- c("setup")
figure_paths <- list()
written_tables <- character(0)
diff_results <- NULL
csaw_result <- NULL
dba_object <- NULL
consensus_peaks <- NULL
count_matrix <- NULL
occupancy_matrix <- NULL
tool_output <- NULL

sink(stderr())
if (method == "window_edger") {
  need("GenomicRanges", "IRanges", "Rsamtools", "edgeR", "ggplot2")
  sheet_p <- if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) sample_sheet_path else data_path
  if (is.null(sheet_p) || !file.exists(sheet_p)) {
    fail("window_edger requires a sample sheet CSV (SampleID, Condition, bamReads): ", sheet_p)
  }
  sample_sheet <- utils::read.csv(sheet_p, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  if (!all(c("SampleID", "Condition", "bamReads") %in% colnames(sample_sheet))) {
    fail("sample sheet missing SampleID, Condition, or bamReads columns")
  }
  if (anyDuplicated(sample_sheet$SampleID) > 0L) {
    fail("sample sheet contains duplicate SampleID entries")
  }
  sheet_dir <- dirname(normalizePath(sheet_p, mustWork = FALSE))
  bams <- vapply(sample_sheet$bamReads, function(p) {
    if (file.exists(p)) return(p)
    alt <- file.path(sheet_dir, p)
    if (file.exists(alt)) return(alt)
    p
  }, character(1))
  if (any(!file.exists(bams))) {
    fail("missing BAM file(s): ", paste(bams[!file.exists(bams)], collapse = ", "))
  }
  bam_paths <- unname(bams)

  hdr <- Rsamtools::scanBamHeader(bam_paths[[1L]])[[1L]]$targets
  if (length(hdr) == 0L) fail("BAM header reports no reference chromosomes")
  w_width <- max(100L, as.integer(window_width))
  w_step <- max(50L, as.integer(window_spacing))

  if (w_step >= w_width) {
    windows <- GenomicRanges::tileGenome(seqlengths = hdr, tilewidth = w_width, cut.last.tile.in.chrom = TRUE)
  } else {
    chrom_gr <- GenomicRanges::GRanges(seqnames = names(hdr), ranges = IRanges::IRanges(start = 1L, end = as.integer(hdr)))
    windows <- unlist(IRanges::slidingWindows(chrom_gr, width = w_width, step = w_step), use.names = FALSE)
  }
  GenomeInfoDb::seqlengths(windows) <- hdr[as.character(GenomeInfoDb::seqlevels(windows))]

  if (!is.null(blacklist_path) && nzchar(blacklist_path)) {
    if (!file.exists(blacklist_path)) fail("blacklist not found: ", blacklist_path)
    bl <- harmonize_seqlevels(rtracklayer::import(blacklist_path), GenomeInfoDb::seqlevels(windows))
    windows <- windows[!IRanges::overlapsAny(windows, bl, ignore.strand = TRUE)]
  } else if (!is.null(genome) && nzchar(genome) && tolower(genome) %in% names(.blacklist_b64)) {
    bl <- harmonize_seqlevels(rtracklayer::import(decode_blacklist(genome)), GenomeInfoDb::seqlevels(windows))
    windows <- windows[!IRanges::overlapsAny(windows, bl, ignore.strand = TRUE)]
  }
  if (length(windows) == 0L) fail("0 genomic windows remaining after tiling/blacklist filtering")

  if (have("GenomicAlignments") && have("SummarizedExperiment")) {
    bfl <- Rsamtools::BamFileList(bam_paths)
    se <- GenomicAlignments::summarizeOverlaps(
      features = windows,
      reads = bfl,
      mode = "Union",
      singleEnd = !isTRUE(paired_end),
      ignore.strand = TRUE,
      inter.feature = FALSE
    )
    cnt_mat <- SummarizedExperiment::assay(se, "counts")
  } else {
    cnt_mat <- sapply(bam_paths, function(bf) {
      alns <- Rsamtools::scanBam(bf, param = Rsamtools::ScanBamParam(what = c("rname", "pos", "qwidth")))[[1L]]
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

  min_samp <- min(2L, ncol(cnt_mat))
  keep_w <- rowSums(cnt_mat >= 3L) >= min_samp | rowSums(cnt_mat) >= max(5L, ncol(cnt_mat))
  if (!any(keep_w)) keep_w <- rowSums(cnt_mat) > 0L
  windows_f <- windows[keep_w]
  cnt_f <- cnt_mat[keep_w, , drop = FALSE]
  if (nrow(cnt_f) < 2L) fail("fewer than 2 genomic windows passed read-count filter")

  contrast_col <- "Condition"
  if (!is.null(contrast) && length(contrast) == 3L) {
    contrast_col <- contrast[[1L]]
    if (!contrast_col %in% colnames(sample_sheet)) {
      fail("contrast column '", contrast_col, "' not found in sample sheet")
    }
    cond_vec <- as.character(sample_sheet[[contrast_col]])
    lvl_case <- contrast[[2L]]
    lvl_ctrl <- contrast[[3L]]
    if (!lvl_case %in% cond_vec) fail("contrast case level '", lvl_case, "' not found in column ", contrast_col)
    if (!lvl_ctrl %in% cond_vec) fail("contrast control level '", lvl_ctrl, "' not found in column ", contrast_col)
    if (identical(lvl_case, lvl_ctrl)) fail("contrast case and control levels must differ")
    sub_mask <- cond_vec %in% c(lvl_ctrl, lvl_case)
    cnt_f <- cnt_f[, sub_mask, drop = FALSE]
    cond_vec <- cond_vec[sub_mask]
  } else {
    cond_vec <- as.character(sample_sheet$Condition)
    lvls <- sort(unique(cond_vec))
    if (length(lvls) < 2L) fail("window_edger needs at least two conditions")
    lvl_ctrl <- lvls[[1L]]
    lvl_case <- lvls[[length(lvls)]]
  }
  n_case <- sum(cond_vec == lvl_case)
  n_ctrl <- sum(cond_vec == lvl_ctrl)
  req_members <- max(1L, as.integer(min_members))
  if (n_case < req_members || n_ctrl < req_members) {
    fail(sprintf("insufficient replicates for contrast %s vs %s (%d vs %d; requires >= %d per group)",
                 lvl_case, lvl_ctrl, n_case, n_ctrl, req_members))
  }
  if (any(colSums(cnt_f) == 0)) {
    zero_s <- colnames(cnt_f)[colSums(cnt_f) == 0]
    fail("zero total reads in filtered windows for sample(s): ", paste(zero_s, collapse = ", "))
  }
  other_lvls <- setdiff(sort(unique(cond_vec)), c(lvl_ctrl, lvl_case))
  group <- factor(cond_vec, levels = c(lvl_ctrl, other_lvls, lvl_case))
  design <- stats::model.matrix(~ group)
  if (qr(design)$rank < ncol(design)) {
    fail("design matrix is rank-deficient; cannot fit differential model")
  }
  if (nrow(design) <= qr(design)$rank) {
    fail("no residual degrees of freedom (need biological replicates in at least one group)")
  }

  y <- edgeR::DGEList(counts = cnt_f, group = group)
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = ncol(design))
  win_tab <- qlf$table

  merge_gap <- max(w_width, w_step)
  cand_mask <- !is.na(win_tab$PValue) & !is.na(win_tab$logFC) &
    (win_tab$PValue < 0.05) & (abs(win_tab$logFC) >= lfc_threshold)

  reg_rows <- list()
  if (any(cand_mask)) {
    cand_idx <- which(cand_mask)
    merged_cand <- GenomicRanges::reduce(windows_f[cand_idx], with.revmap = TRUE, min.gapwidth = merge_gap)
    revmap <- S4Vectors::mcols(merged_cand)$revmap
    for (ri in seq_along(merged_cand)) {
      ix <- cand_idx[revmap[[ri]]]
      pvals <- sort(pmax(1e-300, as.numeric(win_tab$PValue[ix])))
      k <- length(pvals)
      simes_p <- min(1, min(pvals * k / seq_len(k)))
      best_i <- ix[which.min(win_tab$PValue[ix])]
      n_up <- sum(win_tab$logFC[ix] > 0, na.rm = TRUE)
      n_dn <- sum(win_tab$logFC[ix] < 0, na.rm = TRUE)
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
    bg_pv <- as.numeric(win_tab$PValue[bg_idx])
    bg_pv <- ifelse(is.na(bg_pv), NA_real_, pmax(1e-300, bg_pv))
    reg_rows[[length(reg_rows) + 1L]] <- data.frame(
      seqnames = as.character(GenomeInfoDb::seqnames(bg_gr)),
      start = GenomicRanges::start(bg_gr),
      end = GenomicRanges::end(bg_gr),
      width = GenomicRanges::width(bg_gr),
      n_windows = 1L,
      best_logFC = round(as.numeric(win_tab$logFC[bg_idx]), 4),
      best_logCPM = round(as.numeric(win_tab$logCPM[bg_idx]), 4),
      direction = ifelse(is.na(win_tab$logFC[bg_idx]), "mixed", ifelse(win_tab$logFC[bg_idx] >= 0, "up", "down")),
      pvalue = bg_pv,
      stringsAsFactors = FALSE
    )
  }
  reg_df <- do.call(rbind, reg_rows)
  reg_df$FDR <- stats::p.adjust(reg_df$pvalue, method = "BH")
  reg_df$significant <- !is.na(reg_df$FDR) & !is.na(reg_df$best_logFC) &
    (reg_df$FDR < fdr_threshold) & (abs(reg_df$best_logFC) >= lfc_threshold)
  reg_df <- reg_df[order(reg_df$pvalue, na.last = TRUE), , drop = FALSE]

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
  ma_fig <- show_plot(p_ma, "window-edger-ma", figures_dir = figures_dir)
  if (!is.null(ma_fig)) figure_paths[["window-edger-ma"]] <- ma_fig

  diff_results <- list(
    method = "window_edger",
    contrast = c(contrast_col, lvl_case, lvl_ctrl),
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
  if (!is.null(output_object) && nzchar(output_object)) {
    reg_gr <- df_to_granges(reg_df, "window_edger regions")
    saveRDS(reg_gr, output_object)
    tool_output <- output_object
    analysis_steps <- c(analysis_steps, "save")
  }
} else if (method == "csaw") {
  if (!have("csaw")) {
    csaw_result <- list(
      method = "csaw",
      error = paste(
        "csaw is not available on this platform (bioconda has no osx-arm64 build).",
        "Use chip_diff --method window_edger (cross-platform Rsamtools + edgeR QL windows) for broad marks,",
        "DiffBind for narrow peaks, or run csaw on linux-x64 / darwin-x64."
      )
    )
    analysis_steps <- c(analysis_steps, "csaw")
  } else {
    need("csaw", "edgeR", "Rsamtools", "GenomicRanges", "S4Vectors")
    ss <- load_sample_sheet(data_path, sample_sheet_path, build_dba = FALSE)
    sample_sheet <- ss$sample_sheet
    sample_sheet_path <- ss$sample_sheet_path
    analysis_steps <- c(analysis_steps, "load-sample-sheet")

    bams <- load_bams(data_path, bam_paths_arg, bam_dir, sample_sheet, sample_sheet_path)
    bam_paths <- bams$bam_paths
    bam_names <- bams$sample_names
    analysis_steps <- c(analysis_steps, "load-bam")

    idx_match <- match(bam_names, sample_sheet$SampleID)
    if (anyNA(idx_match) && "bamReads" %in% colnames(sample_sheet)) {
      idx_match <- match(normalizePath(bam_paths, mustWork = FALSE),
                         normalizePath(as.character(sample_sheet$bamReads), mustWork = FALSE))
    }
    if (anyNA(idx_match)) fail("every BAM must match a SampleID in the sample sheet")
    sheet_aligned <- sample_sheet[idx_match, , drop = FALSE]

    contrast_col <- "Condition"
    if (!is.null(contrast) && length(contrast) == 3L) {
      contrast_col <- contrast[[1L]]
      if (!contrast_col %in% colnames(sheet_aligned)) {
        fail("contrast column '", contrast_col, "' not found in sample sheet")
      }
      cond_vec <- as.character(sheet_aligned[[contrast_col]])
      lvl_case <- contrast[[2L]]
      lvl_ctrl <- contrast[[3L]]
      if (!lvl_case %in% cond_vec) fail("contrast case level '", lvl_case, "' not found")
      if (!lvl_ctrl %in% cond_vec) fail("contrast control level '", lvl_ctrl, "' not found")
      if (identical(lvl_case, lvl_ctrl)) fail("contrast case and control levels must differ")
      sub_mask <- cond_vec %in% c(lvl_ctrl, lvl_case)
      bam_paths <- bam_paths[sub_mask]
      cond_vec <- cond_vec[sub_mask]
      group <- factor(cond_vec, levels = c(lvl_ctrl, lvl_case))
    } else {
      cond_vec <- as.character(sheet_aligned$Condition)
      lvls <- sort(unique(cond_vec))
      if (length(lvls) < 2L) fail("csaw needs at least two conditions to test")
      lvl_ctrl <- lvls[[1L]]
      lvl_case <- lvls[[length(lvls)]]
      group <- factor(cond_vec, levels = lvls)
    }

    n_case <- sum(cond_vec == lvl_case)
    n_ctrl <- sum(cond_vec == lvl_ctrl)
    req_members <- max(1L, as.integer(min_members))
    if (n_case < req_members || n_ctrl < req_members) {
      fail(sprintf("insufficient replicates for csaw contrast %s vs %s (%d vs %d; requires >= %d per group)",
                   lvl_case, lvl_ctrl, n_case, n_ctrl, req_members))
    }

    design <- stats::model.matrix(~ group)
    if (qr(design)$rank < ncol(design) || nrow(design) <= qr(design)$rank) {
      fail("csaw design matrix is rank-deficient or has no residual degrees of freedom")
    }

    bl_discard <- GenomicRanges::GRanges()
    bam_targets <- tryCatch(names(Rsamtools::scanBamHeader(bam_paths[[1L]])[[1L]]$targets), error = function(e) character(0))
    if (!is.null(blacklist_path) && nzchar(blacklist_path)) {
      if (!file.exists(blacklist_path)) fail("blacklist not found: ", blacklist_path)
      bl_discard <- rtracklayer::import(blacklist_path)
      if (length(bam_targets) > 0L) bl_discard <- harmonize_seqlevels(bl_discard, bam_targets)
    } else if (!is.null(genome) && nzchar(genome) && tolower(genome) %in% names(.blacklist_b64)) {
      bl_discard <- rtracklayer::import(decode_blacklist(genome))
      if (length(bam_targets) > 0L) bl_discard <- harmonize_seqlevels(bl_discard, bam_targets)
    }

    pe_mode <- if (isTRUE(paired_end)) "both" else "none"
    param <- csaw::readParam(pe = pe_mode, dedup = TRUE, minq = 10, discard = bl_discard)
    ext <- if (isTRUE(paired_end)) NA else fragment_size
    data <- csaw::windowCounts(bam_paths, width = csaw_width, spacing = csaw_spacing, ext = ext, param = param)

    binned <- csaw::windowCounts(bam_paths, bin = TRUE, width = 10000, param = param)
    if (exists("filterWindowsGlobal", envir = asNamespace("csaw"), inherits = FALSE)) {
      keep <- csaw::filterWindowsGlobal(data, background = binned)
    } else {
      keep <- csaw::filterWindows(data, background = binned, type = csaw_filter)
    }
    keep_mask <- if (is.logical(keep$filter)) keep$filter else (is.finite(keep$filter) & keep$filter > log2(3))
    if (sum(keep_mask) < 2L && !is.logical(keep$filter)) {
      keep_mask <- is.finite(keep$filter) & keep$filter > 0
    }
    filtered <- data[keep_mask, ]
    if (nrow(filtered) < 2L) fail("fewer than 2 csaw windows passed background filtering")

    normfacs <- csaw::normFactors(binned, se.out = FALSE)

    y <- csaw::asDGEList(filtered, norm.factors = normfacs)
    y <- edgeR::estimateDisp(y, design)
    fit <- edgeR::glmQLFit(y, design, robust = TRUE)
    res <- edgeR::glmQLFTest(fit, coef = ncol(design))

    merged <- csaw::mergeWindows(SummarizedExperiment::rowRanges(filtered), tol = csaw_spacing)
    comb <- csaw::combineTests(merged$id, res$table)
    regions <- merged$region
    S4Vectors::mcols(regions) <- comb

    region_df <- as.data.frame(regions)
    if ("FDR" %in% colnames(region_df)) region_df <- region_df[order(region_df$FDR, na.last = TRUE), , drop = FALSE]
    sig <- if ("FDR" %in% colnames(region_df)) sum(region_df$FDR < fdr_threshold, na.rm = TRUE) else 0L
    csaw_result <- list(
      method = "csaw",
      window_width = csaw_width,
      window_spacing = csaw_spacing,
      filter = csaw_filter,
      n_windows = nrow(filtered),
      n_regions = length(regions),
      n_significant = as.integer(sig),
      fdr_threshold = fdr_threshold,
      table = utils::head(region_df, top_n),
      full_table = region_df,
      note = if (nlevels(group) > 2L)
        "more than two conditions: coef tests the last level vs the first; set explicit contrasts for others"
        else NULL
    )
    analysis_steps <- c(analysis_steps, "csaw")
    if (!is.null(output_object) && nzchar(output_object)) {
      written_tables <- save_chip_outputs(output_object = output_object, csaw_result = csaw_result)
      tool_output <- output_object
      analysis_steps <- c(analysis_steps, "save")
    }
  }
} else {
  # DiffBind DESeq2 or edgeR route
  need("DiffBind", "GenomicRanges", "GenomicAlignments", "Rsamtools", "rtracklayer", "IRanges", "SummarizedExperiment")
  ss <- load_sample_sheet(data_path, sample_sheet_path, build_dba = TRUE)
  sample_sheet <- ss$sample_sheet
  dba_object <- ss$dba_object
  sample_sheet_path <- ss$sample_sheet_path
  analysis_steps <- c(analysis_steps, "load-sample-sheet")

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

  if (!is.null(contrast) && length(contrast) == 3L) {
    dba_object <- DiffBind::dba.contrast(dba_object, contrast = contrast, minMembers = as.integer(min_members))
  } else {
    dba_object <- DiffBind::dba.contrast(dba_object, categories = DiffBind::DBA_CONDITION, minMembers = as.integer(min_members))
  }

  dba_method <- if (method == "edger") DiffBind::DBA_EDGER else DiffBind::DBA_DESEQ2
  label_method <- if (method == "edger") "edgeR" else "DESeq2"
  fig_name <- if (method == "edger") "diff-ma-edger" else "diff-ma-deseq2"

  dba_object <- DiffBind::dba.analyze(dba_object, method = dba_method)
  report <- DiffBind::dba.report(
    dba_object, method = dba_method,
    th = fdr_threshold, fold = lfc_threshold, bUsePval = FALSE
  )
  report_df <- if (is.null(report)) data.frame() else as.data.frame(report)
  if (nrow(report_df) > 0L && "FDR" %in% colnames(report_df)) {
    report_df <- report_df[order(report_df$FDR, na.last = TRUE), , drop = FALSE]
  }
  ma_fig <- show_plot_fn(
    function() DiffBind::dba.plotMA(dba_object, method = dba_method, th = fdr_threshold),
    fig_name, figures_dir = figures_dir
  )
  if (!is.null(ma_fig)) figure_paths[[fig_name]] <- ma_fig

  diff_results <- list(
    method = label_method,
    fdr_threshold = fdr_threshold,
    lfc_threshold = lfc_threshold,
    n_significant = nrow(report_df),
    n_tested = if (!is.null(dba_object$binding)) nrow(dba_object$binding) else nrow(count_matrix),
    table = utils::head(report_df, top_n),
    full_table = report_df
  )
  analysis_steps <- c(analysis_steps, if (method == "edger") "diff-edger" else "diff-deseq2")

  if (!is.null(output_object) && nzchar(output_object)) {
    written_tables <- save_chip_outputs(
      output_object = output_object,
      dba_object = dba_object,
      consensus_peaks = consensus_peaks,
      count_matrix = count_matrix,
      occupancy_matrix = occupancy_matrix,
      diff_results = diff_results
    )
    tool_output <- output_object
    analysis_steps <- c(analysis_steps, "save")
  }
}
sink()

result <- if (!is.null(csaw_result)) csaw_result else diff_results
if (is.null(result)) {
  emit(list(input = data_path, output = tool_output,
            error = "no differential result was produced", steps = chr(analysis_steps)))
} else {
  n_tested <- if (!is.null(result$n_tested)) result$n_tested else result$n_regions
  sci_ctx <- if (!is.null(result$table) && is.character(result$table) && length(result$table) == 1L && nzchar(result$table)) {
    ctx <- list()
    ctx[[result$table]] <- list(valueSemantics = "de_stats")
    ctx
  } else {
    NULL
  }
  emit(list(
    input = data_path,
    output = tool_output,
    method = result$method,
    fdr_threshold = fdr_threshold,
    lfc_threshold = lfc_threshold,
    n_significant = result$n_significant,
    n_tested = n_tested,
    n_windows = result$n_windows,
    n_regions = result$n_regions,
    table = result$table,
    tables = chr(written_tables),
    note = result$note,
    error = result$error,
    figures = chr(unlist(figure_paths, use.names = FALSE)),
    steps = chr(analysis_steps),
    scientificContext = sci_ctx
  ))
}
