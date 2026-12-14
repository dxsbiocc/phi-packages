#!/usr/bin/env Rscript
# gen_hrd_msi.R — scarHRD/Marquard genomic scar HRD scores (HRD-LOH, TAI, LST, hrd_sum)
# from allele-specific CNV segments (ASCAT/Sequenza/FACETS/PURPLE) + MSIsensor-pro/Mantis
# or MAF frameshift indel MSI surrogate integration.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--segments", dest = "segments", type = "character", default = NULL),
  list(flag = "--msi_table", dest = "msi_table", type = "character", default = NULL),
  list(flag = "--maf", dest = "maf", type = "character", default = NULL),
  list(flag = "--genome", dest = "genome", type = "character", default = "hg38"),
  list(flag = "--hrd_cutoff", dest = "hrd_cutoff", type = "integer", default = 42L),
  list(flag = "--msi_pct_cutoff", dest = "msi_pct_cutoff", type = "double", default = 3.5),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Compute scarHRD scores (LOH/TAI/LST) and integrate MSI status")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
if (is.null(opts$segments) && is.null(opts$msi_table) && is.null(opts$maf)) {
  fail("Provide at least one of --segments, --msi_table, or --maf.")
}

# hg38 / hg19 autosomal centromere midpoints (bp) for TAI / LST
cent_hg38 <- c(
  chr1 = 123.4e6, chr2 = 93.9e6, chr3 = 90.9e6, chr4 = 50.0e6, chr5 = 48.8e6,
  chr6 = 59.8e6, chr7 = 60.1e6, chr8 = 45.2e6, chr9 = 43.0e6, chr10 = 39.8e6,
  chr11 = 53.4e6, chr12 = 35.5e6, chr13 = 17.7e6, chr14 = 17.2e6, chr15 = 19.0e6,
  chr16 = 36.8e6, chr17 = 25.1e6, chr18 = 18.5e6, chr19 = 26.2e6, chr20 = 28.1e6,
  chr21 = 12.0e6, chr22 = 15.0e6
)

hrd_df <- NULL
if (!is.null(opts$segments) && nzchar(opts$segments) && file.exists(opts$segments)) {
  sg <- read_table(opts$segments)
  lc <- tolower(colnames(sg))
  s_c <- colnames(sg)[which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]]
  ch_c <- colnames(sg)[which(lc %in% c("chrom", "chr", "chromosome"))[1L]]
  st_c <- colnames(sg)[which(lc %in% c("start", "startpos", "loc.start"))[1L]]
  en_c <- colnames(sg)[which(lc %in% c("end", "endpos", "loc.end"))[1L]]
  maj_c <- colnames(sg)[which(lc %in% c("nmajor", "major_cn", "a", "cn_major"))[1L]]
  min_c <- colnames(sg)[which(lc %in% c("nminor", "minor_cn", "b", "cn_minor"))[1L]]
  tot_c <- colnames(sg)[which(lc %in% c("total_cn", "tcn", "cn"))[1L]]
  if (is.na(s_c) || is.na(ch_c) || is.na(st_c) || is.na(en_c) || is.na(min_c)) {
    fail("Allele-specific segments require sample, chrom, start, end, and nMinor/minor_cn columns.")
  }
  seg <- data.frame(
    sample = trimws(as.character(sg[[s_c]])),
    chrom = ifelse(startsWith(as.character(sg[[ch_c]]), "chr"), as.character(sg[[ch_c]]), paste0("chr", as.character(sg[[ch_c]]))),
    start = as.numeric(sg[[st_c]]),
    end = as.numeric(sg[[en_c]]),
    nMinor = round(as.numeric(sg[[min_c]])),
    nMajor = if (!is.na(maj_c)) round(as.numeric(sg[[maj_c]])) else round(as.numeric(sg[[tot_c]]) - as.numeric(sg[[min_c]])),
    stringsAsFactors = FALSE
  )
  seg <- seg[seg$chrom %in% names(cent_hg38), , drop = FALSE]
  seg$len <- pmax(0, seg$end - seg$start)
  seg$tcn <- seg$nMajor + seg$nMinor

  by_s <- split(seg, seg$sample)
  hrd_df <- do.call(rbind, lapply(names(by_s), function(sm) {
    d <- by_s[[sm]]
    # HRD-LOH: LOH (nMinor == 0 & nMajor >= 1) segments > 15 Mb but not whole chromosome
    loh <- 0L; tai <- 0L; lst <- 0L
    for (ch in unique(d$chrom)) {
      dc <- d[d$chrom == ch, , drop = FALSE]
      dc <- dc[order(dc$start), , drop = FALSE]
      chr_span <- max(dc$end) - min(dc$start)
      loh <- loh + sum(dc$nMinor == 0 & dc$nMajor >= 1 & dc$len > 15e6 & dc$len < 0.9 * chr_span)
      cent <- cent_hg38[[ch]]
      # TAI: telomeric allelic imbalance (>11 Mb extending to telomere, not crossing centromere)
      ai <- dc$nMajor != dc$nMinor & dc$len > 11e6
      if (nrow(dc) > 1L) {
        if (ai[[1L]] && dc$end[[1L]] < cent) tai <- tai + 1L
        if (ai[[nrow(dc)]] && dc$start[[nrow(dc)]] > cent) tai <- tai + 1L
      }
      # LST: adjacent segments >= 10 Mb separated by <= 3 Mb on same chromosome arm with different CN
      big <- dc[dc$len >= 10e6, , drop = FALSE]
      if (nrow(big) >= 2L) {
        for (k in seq_len(nrow(big) - 1L)) {
          same_arm <- (big$end[[k]] < cent && big$start[[k + 1L]] < cent) || (big$start[[k]] > cent && big$end[[k + 1L]] > cent)
          if (same_arm && (big$start[[k + 1L]] - big$end[[k]]) <= 3e6 && (big$nMajor[[k]] != big$nMajor[[k + 1L]] || big$nMinor[[k]] != big$nMinor[[k + 1L]])) {
            lst <- lst + 1L
          }
        }
      }
    }
    hrd_sum <- loh + tai + lst
    data.frame(sample = sm, hrd_loh = loh, tai = tai, lst = lst, hrd_sum = hrd_sum,
               hrd_status = ifelse(hrd_sum >= opts$hrd_cutoff, "HRD-Positive", "HRD-Negative"), stringsAsFactors = FALSE)
  }))
}

msi_df <- NULL
if (!is.null(opts$msi_table) && nzchar(opts$msi_table) && file.exists(opts$msi_table)) {
  mt <- read_table(opts$msi_table)
  lc <- tolower(colnames(mt))
  s_c <- colnames(mt)[which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]]
  p_c <- colnames(mt)[which(lc %in% c("msi_pct", "percent", "msi_score", "pct_unstable"))[1L]]
  if (is.na(s_c)) s_c <- colnames(mt)[[1L]]
  if (is.na(p_c)) p_c <- colnames(mt)[[ncol(mt)]]
  pct <- suppressWarnings(as.numeric(mt[[p_c]]))
  msi_df <- data.frame(
    sample = trimws(as.character(mt[[s_c]])),
    msi_pct = round(pct, 3),
    msi_status = ifelse(pct >= opts$msi_pct_cutoff, "MSI-H", "MSS"),
    stringsAsFactors = FALSE
  )
} else if (!is.null(opts$maf) && nzchar(opts$maf) && file.exists(opts$maf)) {
  mf <- read_table(opts$maf)
  by_s <- split(mf, as.character(mf$Tumor_Sample_Barcode))
  msi_df <- do.call(rbind, lapply(names(by_s), function(sm) {
    d <- by_s[[sm]]
    n_fs <- sum(d$Variant_Classification %in% c("Frame_Shift_Del", "Frame_Shift_Ins"))
    n_snv <- sum(d$Variant_Type == "SNP")
    ratio <- n_fs / max(1L, n_snv)
    data.frame(sample = sm, frameshift_indels = n_fs, indel_snv_ratio = round(ratio, 4),
               msi_status = ifelse(n_fs >= 20L & ratio >= 0.10, "MSI-H_Surrogate", "MSS_Surrogate"), stringsAsFactors = FALSE)
  }))
}

out_df <- if (!is.null(hrd_df) && !is.null(msi_df)) {
  merge(hrd_df, msi_df, by = "sample", all = TRUE)
} else if (!is.null(hrd_df)) hrd_df else msi_df

out_tsv <- file.path(opts$output_dir, "hrd_msi_summary.tsv")
write_tsv(out_df, out_tsv)

figures <- character(0)
if (!is.null(hrd_df) && nrow(hrd_df) > 0L) {
  p <- ggplot2::ggplot(hrd_df, ggplot2::aes(x = stats::reorder(sample, -hrd_sum), y = hrd_sum, fill = hrd_status)) +
    ggplot2::geom_hline(yintercept = opts$hrd_cutoff, linetype = "dashed", color = "#475569") +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::scale_fill_manual(values = c("HRD-Positive" = "#cc503e", "HRD-Negative" = "#1d6996")) +
    ggplot2::labs(title = "Genomic Scar HRD Score Landscape (LOH + TAI + LST)",
                  subtitle = paste0("HRD+ cutoff = ", opts$hrd_cutoff, " | HRD+ samples: ", sum(hrd_df$hrd_status == "HRD-Positive"), "/", nrow(hrd_df)),
                  x = NULL, y = "HRD Sum Score", fill = NULL) +
    theme_phi(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom")
  fig_path <- file.path(opts$output_dir, "hrd_msi_landscape.png")
  save_ggplot(p, fig_path, width = 9.0, height = 5.2)
  figures <- c(figures, fig_path)
}

art <- write_artifact(out_tsv, "gen_hrd_msi", "HRD & MSI Biomarker Summary", inputs = c(opts$segments, opts$msi_table, opts$maf))

emit(list(
  n_samples = nrow(out_df),
  n_hrd_positive = if ("hrd_status" %in% colnames(out_df)) sum(out_df$hrd_status == "HRD-Positive", na.rm = TRUE) else NULL,
  n_msi_high = if ("msi_status" %in% colnames(out_df)) sum(grepl("^MSI-H", out_df$msi_status), na.rm = TRUE) else NULL,
  hrd_msi_tsv = normalizePath(out_tsv, mustWork = FALSE),
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = list(art)
))
