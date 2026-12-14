#!/usr/bin/env Rscript
# gen_cnv.R — Copy-number segment analysis (.seg/.tsv from CBS or CNVkit):
# per-sample Fraction Genome Altered (FGA), chromosome-level gain/loss/amp/del burden,
# and optional clinical group FGA comparison (Mann-Whitney / Kruskal-Wallis).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--seg", dest = "seg", type = "character", required = TRUE),
  list(flag = "--gain_threshold", dest = "gain_threshold", type = "double", default = 0.2),
  list(flag = "--loss_threshold", dest = "loss_threshold", type = "double", default = -0.2),
  list(flag = "--amp_threshold", dest = "amp_threshold", type = "double", default = 0.8),
  list(flag = "--del_threshold", dest = "del_threshold", type = "double", default = -0.8),
  list(flag = "--clinical", dest = "clinical", type = "character", default = NULL),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Copy-number FGA and chromosome-level gain/loss burden analysis")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
seg <- read_table(opts$seg)
lc <- tolower(colnames(seg))
s_i <- which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]
c_i <- which(lc %in% c("chromosome", "chrom", "chr"))[1L]
st_i <- which(lc %in% c("start", "loc.start", "start_position"))[1L]
en_i <- which(lc %in% c("end", "loc.end", "end_position"))[1L]
m_i <- which(lc %in% c("segment_mean", "seg.mean", "log2", "cn_log2"))[1L]
if (any(is.na(c(s_i, c_i, st_i, en_i, m_i)))) fail("Segment table must contain Sample, Chromosome, Start, End, Segment_Mean columns.")

df <- data.frame(
  sample = trimws(as.character(seg[[s_i]])),
  chrom = trimws(as.character(seg[[c_i]])),
  start = suppressWarnings(as.numeric(seg[[st_i]])),
  end = suppressWarnings(as.numeric(seg[[en_i]])),
  seg_mean = suppressWarnings(as.numeric(seg[[m_i]])),
  stringsAsFactors = FALSE
)
df$width <- pmax(0, df$end - df$start)
df <- df[is.finite(df$width) & df$width > 0 & is.finite(df$seg_mean), , drop = FALSE]

by_s <- split(df, df$sample)
fga_rows <- lapply(names(by_s), function(sm) {
  d <- by_s[[sm]]
  tot <- sum(d$width)
  gain_bp <- sum(d$width[d$seg_mean >= opts$gain_threshold])
  loss_bp <- sum(d$width[d$seg_mean <= opts$loss_threshold])
  amp_bp <- sum(d$width[d$seg_mean >= opts$amp_threshold])
  del_bp <- sum(d$width[d$seg_mean <= opts$del_threshold])
  data.frame(
    sample = sm,
    total_bp = tot,
    fga = round((gain_bp + loss_bp) / max(1, tot), 5),
    frac_gain = round(gain_bp / max(1, tot), 5),
    frac_loss = round(loss_bp / max(1, tot), 5),
    frac_amp = round(amp_bp / max(1, tot), 5),
    frac_del = round(del_bp / max(1, tot), 5),
    stringsAsFactors = FALSE
  )
})
fga_df <- do.call(rbind, fga_rows)
fga_df <- fga_df[order(-fga_df$fga), , drop = FALSE]

# Chromosome-level alteration summary
by_c <- split(df, df$chrom)
chr_df <- do.call(rbind, lapply(names(by_c), function(ch) {
  d <- by_c[[ch]]
  tot <- sum(d$width)
  data.frame(
    chrom = ch,
    frac_gain = round(sum(d$width[d$seg_mean >= opts$gain_threshold]) / max(1, tot), 4),
    frac_loss = round(sum(d$width[d$seg_mean <= opts$loss_threshold]) / max(1, tot), 4),
    mean_log2 = round(stats::weighted.mean(d$seg_mean, d$width), 4),
    stringsAsFactors = FALSE
  )
}))

# Optional clinical group comparison
group_p <- NULL
if (!is.null(opts$clinical) && !is.null(opts$group_col) && file.exists(opts$clinical)) {
  cl <- read_table(opts$clinical)
  scol <- if (!is.null(opts$sample_col) && opts$sample_col %in% colnames(cl)) opts$sample_col else colnames(cl)[[1L]]
  if (opts$group_col %in% colnames(cl)) {
    idx <- match(fga_df$sample, as.character(cl[[scol]]))
    fga_df$group <- ifelse(is.na(idx), NA_character_, as.character(cl[[opts$group_col]][idx]))
    sub_g <- fga_df[!is.na(fga_df$group), , drop = FALSE]
    if (length(unique(sub_g$group)) == 2L) group_p <- signif(stats::wilcox.test(fga ~ group, data = sub_g)$p.value, 4)
    else if (length(unique(sub_g$group)) > 2L) group_p <- signif(stats::kruskal.test(fga ~ factor(group), data = sub_g)$p.value, 4)
  }
}

fga_tsv <- file.path(opts$output_dir, "sample_fga.tsv")
chr_tsv <- file.path(opts$output_dir, "chromosome_cnv_summary.tsv")
write_tsv(fga_df, fga_tsv)
write_tsv(chr_df, chr_tsv)

p <- ggplot2::ggplot(head(fga_df, 40L), ggplot2::aes(x = stats::reorder(sample, -fga), y = fga)) +
  ggplot2::geom_col(fill = "#1d6996", width = 0.72) +
  ggplot2::labs(title = "Fraction Genome Altered (FGA) per Sample",
                subtitle = paste0("Median FGA = ", round(stats::median(fga_df$fga), 3),
                                  if (!is.null(group_p)) paste0(" | Group comparison p = ", group_p) else ""),
                x = NULL, y = "Fraction Genome Altered (FGA)") +
  theme_phi(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

fig_path <- file.path(opts$output_dir, "cnv_fga.png")
save_ggplot(p, fig_path, width = 9.0, height = 5.2)

art <- write_artifact(fga_tsv, "gen_cnv", "Per-Sample Fraction Genome Altered (FGA)", inputs = opts$seg)

emit(list(
  seg = normalizePath(opts$seg, mustWork = FALSE),
  n_samples = nrow(fga_df),
  median_fga = round(stats::median(fga_df$fga), 4),
  group_pvalue = group_p,
  fga_tsv = normalizePath(fga_tsv, mustWork = FALSE),
  chromosome_tsv = normalizePath(chr_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
