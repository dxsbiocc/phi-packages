#!/usr/bin/env Rscript
# gen_tmb_ith.R — FoCR-compliant Tumor Mutational Burden (TMB = coding non-synonymous
# mutations / capture_size_mb) and Mroz/Rocco MATH score (100 * MAD(VAF) / median(VAF))
# with optional GenomicRanges CNV-segment exclusion and clinical group comparison.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")
require_pkg("patchwork")

opts <- parse_cli(list(
  list(flag = "--maf", dest = "maf", type = "character", required = TRUE),
  list(flag = "--capture_size_mb", dest = "capture_size_mb", type = "double", required = TRUE),
  list(flag = "--min_vaf", dest = "min_vaf", type = "double", default = 0.05),
  list(flag = "--vaf_col", dest = "vaf_col", type = "character", default = NULL),
  list(flag = "--seg", dest = "seg", type = "character", default = NULL),
  list(flag = "--cnv_seg_cutoff", dest = "cnv_seg_cutoff", type = "double", default = 0.2),
  list(flag = "--clinical", dest = "clinical", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Compute FoCR TMB and Mroz/Rocco MATH intratumor heterogeneity")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
if (!is.finite(opts$capture_size_mb) || opts$capture_size_mb <= 0) fail("--capture_size_mb must be > 0.")

df <- read_table(opts$maf)
df$.vaf <- detect_vaf_vector(df, opts$vaf_col)
has_vaf <- mean(is.finite(df$.vaf)) > 0.1

# Optional CNV exclusion mask for MATH via GenomicRanges
df$.in_cnv <- FALSE
if (!is.null(opts$seg) && nzchar(opts$seg) && file.exists(opts$seg) && all(c("Chromosome", "Start_Position") %in% colnames(df))) {
  require_pkg("GenomicRanges")
  require_pkg("IRanges")
  sg <- read_table(opts$seg)
  lc <- tolower(colnames(sg))
  s_i <- which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]
  c_i <- which(lc %in% c("chromosome", "chrom", "chr"))[1L]
  st_i <- which(lc %in% c("start", "loc.start"))[1L]
  en_i <- which(lc %in% c("end", "loc.end"))[1L]
  m_i <- which(lc %in% c("segment_mean", "seg.mean", "log2"))[1L]
  if (!any(is.na(c(s_i, c_i, st_i, en_i, m_i)))) {
    alt_sg <- sg[abs(suppressWarnings(as.numeric(sg[[m_i]]))) >= opts$cnv_seg_cutoff, , drop = FALSE]
    for (sm in unique(as.character(df$Tumor_Sample_Barcode))) {
      m_idx <- which(df$Tumor_Sample_Barcode == sm)
      s_sub <- alt_sg[as.character(alt_sg[[s_i]]) == sm, , drop = FALSE]
      if (nrow(s_sub) > 0L && length(m_idx) > 0L) {
        g1 <- GenomicRanges::GRanges(seqnames = as.character(df$Chromosome[m_idx]),
                                     ranges = IRanges::IRanges(start = as.integer(df$Start_Position[m_idx]), width = 1L))
        g2 <- GenomicRanges::GRanges(seqnames = as.character(s_sub[[c_i]]),
                                     ranges = IRanges::IRanges(start = as.integer(s_sub[[st_i]]), end = as.integer(s_sub[[en_i]])))
        df$.in_cnv[m_idx] <- GenomicRanges::countOverlaps(g1, g2) > 0L
      }
    }
  }
}

samples <- sort(unique(as.character(df$Tumor_Sample_Barcode)))
rows <- lapply(samples, function(sm) {
  d <- df[df$Tumor_Sample_Barcode == sm, , drop = FALSE]
  if (has_vaf) d <- d[is.na(d$.vaf) | d$.vaf >= opts$min_vaf, , drop = FALSE]
  n_nonsyn <- sum(d$Variant_Classification %in% NONSYN_CLASSES)
  tmb <- n_nonsyn / opts$capture_size_mb
  vafs <- d$.vaf[is.finite(d$.vaf) & !d$.in_cnv]
  math <- if (length(vafs) >= 5L && stats::median(vafs) > 0) 100 * stats::mad(vafs, constant = 1.4826) / stats::median(vafs) else NA_real_
  data.frame(
    sample = sm,
    n_nonsyn = n_nonsyn,
    tmb_per_mb = round(tmb, 4),
    tmb_high_ge10 = tmb >= 10,
    n_math_variants = length(vafs),
    math_score = if (is.finite(math)) round(math, 3) else NA_real_,
    stringsAsFactors = FALSE
  )
})
out_df <- do.call(rbind, rows)

tmb_p <- NULL; math_p <- NULL
if (!is.null(opts$clinical) && !is.null(opts$group_col) && file.exists(opts$clinical)) {
  cl <- read_table(opts$clinical)
  scol <- if (!is.null(opts$sample_col) && opts$sample_col %in% colnames(cl)) opts$sample_col else colnames(cl)[[1L]]
  if (opts$group_col %in% colnames(cl)) {
    idx <- match(out_df$sample, as.character(cl[[scol]]))
    out_df$group <- ifelse(is.na(idx), NA_character_, as.character(cl[[opts$group_col]][idx]))
    sg <- out_df[!is.na(out_df$group), , drop = FALSE]
    if (length(unique(sg$group)) == 2L) {
      tmb_p <- signif(stats::wilcox.test(tmb_per_mb ~ group, data = sg)$p.value, 4)
      if (sum(is.finite(sg$math_score)) >= 6L) math_p <- signif(stats::wilcox.test(math_score ~ group, data = sg)$p.value, 4)
    } else if (length(unique(sg$group)) > 2L) {
      tmb_p <- signif(stats::kruskal.test(tmb_per_mb ~ factor(group), data = sg)$p.value, 4)
      if (sum(is.finite(sg$math_score)) >= 6L) math_p <- signif(stats::kruskal.test(math_score ~ factor(group), data = sg)$p.value, 4)
    }
  }
}

out_tsv <- file.path(opts$output_dir, "tmb_math_summary.tsv")
write_tsv(out_df, out_tsv)

p1 <- ggplot2::ggplot(out_df, ggplot2::aes(x = stats::reorder(sample, -tmb_per_mb), y = tmb_per_mb)) +
  ggplot2::geom_hline(yintercept = 10, linetype = "dashed", color = "#cc503e") +
  ggplot2::geom_col(fill = "#1d6996", width = 0.72) +
  ggplot2::labs(title = "Tumor Mutational Burden (TMB)", subtitle = paste0("Median = ", round(stats::median(out_df$tmb_per_mb), 2), " mut/Mb"),
                x = NULL, y = "TMB (mutations / Mb)") +
  theme_phi(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

math_sub <- out_df[is.finite(out_df$math_score), , drop = FALSE]
p2 <- if (nrow(math_sub) > 0L) {
  ggplot2::ggplot(math_sub, ggplot2::aes(x = stats::reorder(sample, -math_score), y = math_score)) +
    ggplot2::geom_col(fill = "#0f8554", width = 0.72) +
    ggplot2::labs(title = "MATH Intratumor Heterogeneity", subtitle = paste0("Median MATH = ", round(stats::median(math_sub$math_score), 1)),
                  x = NULL, y = "MATH Score") +
    theme_phi(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
} else ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::ggtitle("MATH unavailable (no VAF)")

fig_path <- file.path(opts$output_dir, "tmb_math_distribution.png")
save_ggplot(p1 + p2, fig_path, width = 11.4, height = 5.2)

art <- write_artifact(out_tsv, "gen_tmb_ith", "TMB & MATH Summary Table", inputs = opts$maf)

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  capture_size_mb = opts$capture_size_mb,
  n_samples = nrow(out_df),
  median_tmb = round(stats::median(out_df$tmb_per_mb), 4),
  n_tmb_high_ge10 = sum(out_df$tmb_high_ge10),
  median_math = if (nrow(math_sub) > 0L) round(stats::median(math_sub$math_score), 3) else NULL,
  tmb_group_pvalue = tmb_p,
  math_group_pvalue = math_p,
  tmb_math_tsv = normalizePath(out_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
