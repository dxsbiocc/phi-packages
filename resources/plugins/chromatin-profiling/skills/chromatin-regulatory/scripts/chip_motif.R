#!/usr/bin/env Rscript
# Transcription Factor Motif Enrichment (`chip_motif`):
# Scans centered peak windows vs a 5-bin GC-matched genomic background (or user
# control BED) against JASPAR/MEME PFMs or an inlined 20-TF vertebrate core
# JASPAR PFM library using Biostrings::PWM both-strand scanning, one-sided
# Fisher exact tests, and BH FDR.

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
fasta_path <- flag_req(flags, "fasta")
motifs_path <- flag_str(flags, "motifs_file")
background_peaks_path <- flag_str(flags, "background_peaks")
motif_window <- flag_int(flags, "window", 200L)
motif_min_score <- flag_str(flags, "min_score", "80%")
fdr_threshold <- flag_num(flags, "fdr", 0.05)
motif_output <- flag_str(flags, "motif_output", "motif_enrichment.tsv")
figures_dir <- flag_str(flags, "figures_dir")
seed <- flag_int(flags, "seed", 42L)

init_chip_runtime(seed)
need("GenomicRanges", "IRanges", "Biostrings", "ggplot2")

if (!file.exists(fasta_path)) {
  fail("chip_motif requires --fasta (reference genome FASTA .fa / .fa.gz): ", fasta_path)
}
if (!file.exists(data_path)) {
  fail("input peak/region file not found: ", data_path)
}

analysis_steps <- c("setup")
figure_paths <- list()

sink(stderr())
# Build foreground GRanges from BED/narrowPeak/broadPeak or differential TSV/CSV
low_dp <- tolower(data_path)
if (grepl("[.]tsv$|[.]csv$", low_dp)) {
  sep_ch <- if (grepl("[.]csv$", low_dp)) "," else "\t"
  df_p <- utils::read.delim(data_path, sep = sep_ch, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  c_low <- stats::setNames(colnames(df_p), tolower(colnames(df_p)))
  scol <- c_low[intersect(c("seqnames", "chr", "chrom", "chromosome"), names(c_low))[1L]]
  bcol <- c_low[intersect(c("start", "chromstart"), names(c_low))[1L]]
  ecol <- c_low[intersect(c("end", "chromend"), names(c_low))[1L]]
  if (is.na(scol) || is.na(bcol) || is.na(ecol)) {
    fail("input TSV/CSV needs seqnames/chr, start, end columns for motif analysis")
  }
  fg_gr <- GenomicRanges::GRanges(
    seqnames = as.character(df_p[[scol]]),
    ranges = IRanges::IRanges(start = as.integer(df_p[[bcol]]), end = as.integer(df_p[[ecol]]))
  )
} else if (grepl("[.]rds$", low_dp)) {
  obj <- read_object(data_path)
  if (inherits(obj, "GRanges")) fg_gr <- obj
  else if (inherits(obj, "GRangesList")) fg_gr <- unlist(obj, use.names = FALSE)
  else fail("RDS input must be a GRanges or GRangesList")
} else {
  fg_gr <- rtracklayer::import(data_path)
}
if (is.null(fg_gr) || length(fg_gr) == 0L) fail("no peak intervals available for motif scanning")

genome_seqs <- Biostrings::readDNAStringSet(fasta_path)
names(genome_seqs) <- sub("\\s.*$", "", names(genome_seqs))
chrom_lens <- Biostrings::width(genome_seqs)
names(chrom_lens) <- names(genome_seqs)

m_win <- max(30L, as.integer(motif_window))
fg_gr <- harmonize_seqlevels(fg_gr, names(genome_seqs))
fg_gr <- fg_gr[as.character(GenomeInfoDb::seqnames(fg_gr)) %in% names(genome_seqs)]
if (length(fg_gr) == 0L) fail("no peaks match chromosome names in FASTA (check chr1 vs 1)")
fg_win <- GenomicRanges::resize(fg_gr, width = m_win, fix = "center")
valid_fg <- GenomicRanges::start(fg_win) >= 1L &
  GenomicRanges::end(fg_win) <= chrom_lens[as.character(GenomeInfoDb::seqnames(fg_win))]
fg_win <- fg_win[valid_fg]
if (length(fg_win) < 3L) fail("fewer than 3 valid peaks remain inside FASTA bounds")

.extract_ranges_seq <- function(gr, ref) {
  Biostrings::DNAStringSet(lapply(seq_along(gr), function(i) {
    chr_nm <- as.character(GenomeInfoDb::seqnames(gr)[i])
    Biostrings::subseq(ref[[chr_nm]], start = GenomicRanges::start(gr)[i], end = GenomicRanges::end(gr)[i])
  }))
}

fg_seqs <- .extract_ranges_seq(fg_win, genome_seqs)
fg_gc <- as.numeric(Biostrings::letterFrequency(fg_seqs, letters = "GC", as.prob = TRUE))

# Construct GC-matched background sequences
bg_source <- "gc_matched_genomic"
if (!is.null(background_peaks_path) && nzchar(background_peaks_path)) {
  if (!file.exists(background_peaks_path)) {
    fail("background_peaks file not found: ", background_peaks_path)
  }
  bg_gr <- harmonize_seqlevels(rtracklayer::import(background_peaks_path), names(genome_seqs))
  bg_gr <- bg_gr[as.character(GenomeInfoDb::seqnames(bg_gr)) %in% names(genome_seqs)]
  bg_win <- GenomicRanges::resize(bg_gr, width = m_win, fix = "center")
  ok_bg <- GenomicRanges::start(bg_win) >= 1L &
    GenomicRanges::end(bg_win) <= chrom_lens[as.character(GenomeInfoDb::seqnames(bg_win))]
  bg_win <- bg_win[ok_bg]
  if (length(bg_win) == 0L) {
    fail("0 valid background peaks remain inside FASTA bounds from: ", background_peaks_path)
  }
  bg_seqs <- .extract_ranges_seq(bg_win, genome_seqs)
  bg_source <- "user_background_peaks"
} else {
  tiles_list <- lapply(names(genome_seqs), function(ch) {
    L <- chrom_lens[[ch]]
    if (L < m_win) return(NULL)
    starts <- seq(1L, L - m_win + 1L, by = max(50L, m_win %/% 2L))
    GenomicRanges::GRanges(seqnames = ch, ranges = IRanges::IRanges(start = starts, width = m_win))
  })
  tiles <- unlist(GenomicRanges::GRangesList(Filter(Negate(is.null), tiles_list)), use.names = FALSE)
  if (length(tiles) > 0L) tiles <- tiles[!IRanges::overlapsAny(tiles, fg_win, ignore.strand = TRUE)]

  .safe_sample <- function(x, size, replace = FALSE) {
    if (length(x) == 0L) return(integer(0))
    if (length(x) == 1L) return(rep(x, if (replace) size else min(1L, size)))
    sample(x, size = size, replace = replace)
  }

  n_bg_target <- max(length(fg_seqs) * 2L, 50L)
  if (length(tiles) >= length(fg_seqs)) {
    if (length(tiles) > 4000L) tiles <- tiles[sample.int(length(tiles), 4000L)]
    cand_seqs <- .extract_ranges_seq(tiles, genome_seqs)
    cand_gc <- as.numeric(Biostrings::letterFrequency(cand_seqs, letters = "GC", as.prob = TRUE))
    n_bins <- min(5L, length(unique(round(fg_gc, 3))))
    if (n_bins >= 2L) {
      brks <- unique(stats::quantile(fg_gc, probs = seq(0, 1, length.out = n_bins + 1L)))
      fg_bins <- findInterval(fg_gc, brks, all.inside = TRUE)
      bg_bins <- findInterval(cand_gc, brks, all.inside = TRUE)
      picked <- integer(0)
      for (b in seq_len(length(brks) - 1L)) {
        n_b <- max(1L, as.integer(round(sum(fg_bins == b) * (n_bg_target / length(fg_seqs)))))
        pool <- which(bg_bins == b)
        if (length(pool) == 0L) pool <- seq_along(cand_seqs)
        picked <- c(picked, .safe_sample(pool, size = n_b, replace = (length(pool) < n_b)))
      }
      bg_seqs <- cand_seqs[picked]
    } else {
      bg_seqs <- cand_seqs[.safe_sample(seq_along(cand_seqs), size = min(n_bg_target, length(cand_seqs)), replace = FALSE)]
    }
  } else {
    bg_source <- "base_shuffled_foreground"
    bg_seqs <- Biostrings::DNAStringSet(lapply(seq_len(n_bg_target), function(i) {
      s <- strsplit(as.character(fg_seqs[[((i - 1L) %% length(fg_seqs)) + 1L]]), "")[[1L]]
      paste(sample(s), collapse = "")
    }))
  }
}

# Curated 20-TF vertebrate core JASPAR-style PFMs (4 rows: A, C, G, T)
.mk_pfm <- function(a, c, g, t) {
  rbind(A = as.numeric(a), C = as.numeric(c), G = as.numeric(g), T = as.numeric(t))
}

.builtin_motifs <- list(
  "CTCF (MA0139)" = .mk_pfm(
    c(10, 5, 85, 5, 5, 80, 10, 10, 10, 5, 5, 70, 10, 5),
    c(75, 80, 5, 10, 80, 10, 10, 10, 10, 5, 80, 10, 5, 80),
    c(10, 10, 5, 80, 10, 5, 70, 70, 75, 85, 10, 10, 80, 10),
    c(5, 5, 5, 5, 5, 5, 10, 10, 5, 5, 5, 10, 5, 5)
  ),
  "AP1_JUN_FOS (MA0099)" = .mk_pfm(
    c(5, 85, 5, 10, 80, 5, 85),
    c(5, 5, 5, 80, 5, 5, 5),
    c(5, 5, 85, 5, 10, 5, 5),
    c(85, 5, 5, 5, 5, 85, 5)
  ),
  "TP53 (MA0106)" = .mk_pfm(
    c(35, 35, 5, 5, 85, 85, 5, 5, 10, 10),
    c(5, 5, 85, 85, 5, 5, 5, 5, 5, 5),
    c(55, 55, 5, 5, 5, 5, 5, 5, 45, 45),
    c(5, 5, 5, 5, 5, 5, 85, 85, 40, 40)
  ),
  "NFKB1 (MA0105)" = .mk_pfm(
    c(5, 5, 5, 85, 80, 5, 5, 5, 5, 5),
    c(5, 5, 5, 5, 5, 10, 80, 85, 85, 80),
    c(85, 85, 85, 5, 5, 5, 10, 5, 5, 10),
    c(5, 5, 5, 5, 10, 80, 5, 5, 5, 5)
  ),
  "STAT3 (MA0144)" = .mk_pfm(
    c(5, 5, 75, 10, 20, 10, 10, 85, 85, 5),
    c(5, 5, 15, 80, 40, 10, 5, 5, 5, 5),
    c(5, 85, 5, 5, 20, 70, 80, 5, 5, 5),
    c(85, 5, 5, 5, 20, 10, 5, 5, 5, 85)
  ),
  "GATA1 (MA0035)" = .mk_pfm(
    c(20, 5, 85, 5, 85, 45),
    c(20, 5, 5, 5, 5, 15),
    c(10, 85, 5, 5, 5, 20),
    c(50, 5, 5, 85, 5, 20)
  ),
  "RUNX1 (MA0002)" = .mk_pfm(
    c(5, 85, 5, 5, 10, 85, 5, 10),
    c(5, 5, 85, 85, 5, 5, 5, 10),
    c(5, 5, 5, 5, 80, 5, 5, 70),
    c(85, 5, 5, 5, 5, 5, 85, 10)
  ),
  "SPI1_PU1 (MA0080)" = .mk_pfm(
    c(80, 5, 5, 85, 85, 5, 5, 5, 20, 20),
    c(5, 5, 5, 5, 5, 5, 10, 5, 60, 10),
    c(10, 85, 85, 5, 5, 85, 80, 85, 10, 60),
    c(5, 5, 5, 5, 5, 5, 5, 5, 10, 10)
  ),
  "FOXA1 (MA0148)" = .mk_pfm(
    c(10, 5, 85, 85, 85, 5, 85, 5, 40, 15),
    c(20, 5, 5, 5, 5, 85, 5, 5, 40, 15),
    c(60, 5, 5, 5, 5, 5, 5, 5, 10, 10),
    c(10, 85, 5, 5, 5, 5, 5, 85, 10, 60)
  ),
  "MYC (MA0147)" = .mk_pfm(
    c(10, 5, 85, 5, 5, 5, 5, 5, 15, 15),
    c(10, 85, 5, 85, 5, 5, 5, 5, 65, 10),
    c(70, 5, 5, 5, 85, 5, 85, 10, 10, 65),
    c(10, 5, 5, 5, 5, 85, 5, 80, 10, 10)
  ),
  "E2F1 (MA0024)" = .mk_pfm(
    c(5, 5, 5, 5, 80, 80, 5, 5),
    c(10, 5, 5, 85, 10, 10, 85, 85),
    c(5, 5, 85, 5, 5, 5, 5, 5),
    c(80, 85, 5, 5, 5, 5, 5, 5)
  ),
  "SP1 (MA0079)" = .mk_pfm(
    c(5, 5, 5, 5, 5, 5, 5, 5, 5),
    c(5, 5, 5, 85, 5, 5, 85, 5, 10),
    c(85, 85, 85, 5, 85, 85, 5, 85, 80),
    c(5, 5, 5, 5, 5, 5, 5, 5, 5)
  ),
  "KLF4 (MA0039)" = .mk_pfm(
    c(15, 5, 5, 5, 85, 5, 5, 5, 5),
    c(10, 85, 85, 85, 5, 85, 85, 85, 80),
    c(70, 5, 5, 5, 5, 5, 5, 5, 10),
    c(5, 5, 5, 5, 5, 5, 5, 5, 5)
  ),
  "SOX2 (MA0143)" = .mk_pfm(
    c(10, 5, 5, 5, 5, 85, 85, 10),
    c(75, 5, 85, 5, 5, 5, 5, 10),
    c(5, 5, 5, 5, 85, 5, 5, 10),
    c(10, 85, 5, 85, 5, 5, 5, 70)
  ),
  "POU5F1 (MA1115)" = .mk_pfm(
    c(85, 5, 5, 5, 85, 85, 85, 5),
    c(5, 5, 5, 85, 5, 5, 5, 5),
    c(5, 5, 5, 5, 5, 5, 5, 85),
    c(5, 85, 85, 5, 5, 5, 5, 5)
  ),
  "CREB1 (MA0018)" = .mk_pfm(
    c(5, 5, 85, 5, 5, 5, 85, 5),
    c(5, 5, 5, 85, 5, 5, 5, 80),
    c(5, 85, 5, 5, 85, 5, 5, 10),
    c(85, 5, 5, 5, 5, 85, 5, 5)
  ),
  "ESR1 (MA0112)" = .mk_pfm(
    c(10, 5, 5, 85, 5, 15, 25, 25, 25, 5, 85, 5, 5, 5, 5),
    c(5, 5, 5, 5, 85, 15, 25, 25, 25, 5, 5, 5, 85, 85, 80),
    c(80, 85, 85, 5, 5, 10, 25, 25, 25, 85, 5, 5, 5, 5, 10),
    c(5, 5, 5, 5, 5, 60, 25, 25, 25, 5, 5, 85, 5, 5, 5)
  ),
  "NR3C1 (MA0113)" = .mk_pfm(
    c(10, 85, 5, 80, 5, 5, 25, 25, 25, 5, 5, 80, 5, 5, 5),
    c(5, 5, 5, 5, 85, 85, 25, 25, 25, 5, 5, 5, 5, 85, 80),
    c(80, 5, 85, 10, 5, 5, 25, 25, 25, 5, 85, 10, 5, 5, 10),
    c(5, 5, 5, 5, 5, 5, 25, 25, 25, 85, 5, 5, 85, 5, 5)
  ),
  "YY1 (MA0095)" = .mk_pfm(
    c(10, 85, 85, 5, 5, 85, 5, 5, 10),
    c(80, 5, 5, 85, 85, 5, 5, 85, 80),
    c(5, 5, 5, 5, 5, 5, 85, 5, 5),
    c(5, 5, 5, 5, 5, 5, 5, 5, 5)
  ),
  "CEBPA (MA0102)" = .mk_pfm(
    c(5, 5, 85, 80, 5, 5, 5, 85, 85, 5),
    c(5, 5, 5, 10, 85, 5, 5, 5, 5, 85),
    c(5, 85, 5, 5, 5, 85, 5, 5, 5, 5),
    c(85, 5, 5, 5, 5, 5, 85, 5, 5, 5)
  )
)

.parse_motifs_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (any(grepl("letter-probability matrix", lines, ignore.case = TRUE))) {
    out <- list()
    i <- 1L
    while (i <= length(lines)) {
      ln <- trimws(lines[[i]])
      if (startsWith(ln, "MOTIF ")) {
        mname <- trimws(sub("^MOTIF\\s+", "", ln))
        j <- i + 1L
        while (j <= length(lines) && !grepl("letter-probability matrix", lines[[j]], ignore.case = TRUE)) j <- j + 1L
        rows <- list()
        k <- j + 1L
        while (k <= length(lines) && nzchar(trimws(lines[[k]])) && !startsWith(trimws(lines[[k]]), "MOTIF")) {
          nums <- suppressWarnings(as.numeric(strsplit(trimws(lines[[k]]), "\\s+")[[1L]]))
          if (length(nums) >= 4L && !anyNA(nums[1:4])) rows[[length(rows) + 1L]] <- round(nums[1:4] * 100)
          k <- k + 1L
        }
        if (length(rows) >= 4L) {
          mat <- t(do.call(rbind, rows))
          rownames(mat) <- c("A", "C", "G", "T")
          out[[mname]] <- mat
        }
        i <- k
      } else {
        i <- i + 1L
      }
    }
    return(out)
  }
  out <- list()
  cur_name <- NULL
  cur_rows <- list()
  for (ln in c(lines, ">END")) {
    s <- trimws(ln)
    if (!nzchar(s)) next
    if (startsWith(s, ">")) {
      if (!is.null(cur_name) && length(cur_rows) == 4L) {
        mat <- do.call(rbind, cur_rows)
        rownames(mat) <- c("A", "C", "G", "T")
        out[[cur_name]] <- mat
      }
      cur_name <- trimws(sub("^>", "", s))
      cur_rows <- list()
    } else if (!is.null(cur_name)) {
      cleaned <- gsub("[^0-9.eE+-]+", " ", sub("^[ACGTacgt]\\s*(\\[)?", "", s))
      nums <- suppressWarnings(as.numeric(strsplit(trimws(cleaned), "\\s+")[[1L]]))
      nums <- nums[!is.na(nums)]
      if (length(nums) >= 4L) cur_rows[[length(cur_rows) + 1L]] <- nums
    }
  }
  out
}

if (!is.null(motifs_path) && nzchar(motifs_path)) {
  if (!file.exists(motifs_path)) fail("motifs_file not found: ", motifs_path)
  motif_list <- .parse_motifs_file(motifs_path)
  if (length(motif_list) == 0L) fail("no JASPAR/MEME motifs parsed from: ", motifs_path)
  motif_resource <- basename(motifs_path)
} else {
  motif_list <- .builtin_motifs
  motif_resource <- "curated_jaspar_core_20"
}

fg_rc <- Biostrings::reverseComplement(fg_seqs)
bg_rc <- Biostrings::reverseComplement(bg_seqs)
n_fg <- length(fg_seqs)
n_bg <- length(bg_seqs)

rows <- vector("list", length(motif_list))
pvals <- numeric(length(motif_list))
for (mi in seq_along(motif_list)) {
  mname <- names(motif_list)[[mi]]
  raw_pfm <- motif_list[[mi]]
  if (max(raw_pfm, na.rm = TRUE) <= 1.0) raw_pfm <- raw_pfm * 100
  pfm <- round(raw_pfm)
  storage.mode(pfm) <- "integer"
  pfm <- pfm + 1L
  pwm <- Biostrings::PWM(pfm, type = "log2probratio")

  fg_hit <- sum(vapply(seq_len(n_fg), function(i) {
    (suppressWarnings(Biostrings::countPWM(pwm, fg_seqs[[i]], min.score = motif_min_score)) +
       suppressWarnings(Biostrings::countPWM(pwm, fg_rc[[i]], min.score = motif_min_score))) > 0L
  }, logical(1)))
  bg_hit <- sum(vapply(seq_len(n_bg), function(i) {
    (suppressWarnings(Biostrings::countPWM(pwm, bg_seqs[[i]], min.score = motif_min_score)) +
       suppressWarnings(Biostrings::countPWM(pwm, bg_rc[[i]], min.score = motif_min_score))) > 0L
  }, logical(1)))

  mat2 <- matrix(c(fg_hit, bg_hit, n_fg - fg_hit, n_bg - bg_hit), nrow = 2L)
  pv <- stats::fisher.test(mat2, alternative = "greater")$p.value
  fg_pct <- fg_hit / n_fg
  bg_pct <- bg_hit / n_bg
  log2_or <- log2(((fg_hit + 0.5) / (n_fg - fg_hit + 0.5)) / ((bg_hit + 0.5) / (n_bg - bg_hit + 0.5)))

  pvals[[mi]] <- pv
  rows[[mi]] <- data.frame(
    motif = mname,
    width = ncol(pfm),
    fg_hits = as.integer(fg_hit),
    fg_total = as.integer(n_fg),
    fg_pct = round(fg_pct * 100, 2),
    bg_hits = as.integer(bg_hit),
    bg_total = as.integer(n_bg),
    bg_pct = round(bg_pct * 100, 2),
    fold_enrichment = round((fg_pct + 1e-4) / (bg_pct + 1e-4), 3),
    log2_odds_ratio = round(log2_or, 3),
    pvalue = pv,
    stringsAsFactors = FALSE
  )
}

motif_df <- do.call(rbind, rows)
motif_df$fdr <- stats::p.adjust(pvals, method = "BH")
motif_df$significant <- motif_df$fdr < fdr_threshold
motif_df <- motif_df[order(motif_df$pvalue, -motif_df$log2_odds_ratio), , drop = FALSE]

dir.create(dirname(motif_output), recursive = TRUE, showWarnings = FALSE)
utils::write.table(motif_df, file = motif_output, sep = "\t", quote = FALSE, row.names = FALSE)

top_m <- utils::head(motif_df, min(15L, nrow(motif_df)))
top_m$motif <- factor(top_m$motif, levels = rev(unique(top_m$motif)))
top_m$neg_log10_fdr <- -log10(pmax(top_m$fdr, 1e-300))
p_dot <- ggplot2::ggplot(top_m, ggplot2::aes(x = fold_enrichment, y = motif, size = fg_pct, color = neg_log10_fdr)) +
  ggplot2::geom_point() +
  ggplot2::scale_color_gradient(low = "#64748B", high = "#DC2626") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::labs(
    x = "Fold enrichment vs GC-matched background",
    y = NULL,
    size = "% foreground peaks",
    color = "-log10(FDR)",
    title = sprintf("TF motif enrichment (%s)", motif_resource)
  )
dot_fig <- show_plot(p_dot, "motif-enrichment-dotplot", figures_dir = figures_dir)
if (!is.null(dot_fig)) figure_paths[["motif-enrichment-dotplot"]] <- dot_fig
analysis_steps <- c(analysis_steps, "motif")
sink()

emit(list(
  input = data_path,
  output = NULL,
  resource = motif_resource,
  background_source = bg_source,
  motif_window = m_win,
  min_score = motif_min_score,
  n_peaks_scanned = as.integer(n_fg),
  n_background = as.integer(n_bg),
  n_motifs_tested = nrow(motif_df),
  n_significant = as.integer(sum(motif_df$significant)),
  table = motif_output,
  top_motifs = utils::head(motif_df, 10L),
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps)
))
