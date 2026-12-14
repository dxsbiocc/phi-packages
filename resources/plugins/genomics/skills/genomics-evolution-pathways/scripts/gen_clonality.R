#!/usr/bin/env Rscript
# gen_clonality.R — McGranahan/PyClone-inspired Cancer Cell Fraction (CCF) with
# Binomial multiplicity MLE and exact Clopper-Pearson 95% CIs (stats::binom.test),
# local copy-number overlap (GenomicRanges), clonal vs subclonal classification,
# and Williams et al. (2016) neutral evolution tail linearity M(f) ~ 1/f.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--maf", dest = "maf", type = "character", required = TRUE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE),
  list(flag = "--purity_table", dest = "purity_table", type = "character", default = NULL),
  list(flag = "--segments", dest = "segments", type = "character", default = NULL),
  list(flag = "--default_purity", dest = "default_purity", type = "double", default = 0.70),
  list(flag = "--default_cn", dest = "default_cn", type = "integer", default = 2L),
  list(flag = "--clonal_ccf_cutoff", dest = "clonal_ccf_cutoff", type = "double", default = 0.85)
), description = "Estimate Cancer Cell Fraction (CCF), clonal/subclonal status, and neutral tail R^2")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$maf)

# Resolve alt counts, depth, and VAF
vaf <- detect_vaf_vector(df)
alt <- if ("t_alt_count" %in% colnames(df)) suppressWarnings(as.integer(df$t_alt_count)) else rep(NA_integer_, nrow(df))
dep <- if ("t_depth" %in% colnames(df)) suppressWarnings(as.integer(df$t_depth)) else rep(NA_integer_, nrow(df))
if (all(is.na(dep)) && all(c("t_alt_count", "t_ref_count") %in% colnames(df))) {
  dep <- suppressWarnings(as.integer(df$t_alt_count)) + suppressWarnings(as.integer(df$t_ref_count))
}
if (all(is.na(alt)) && any(is.finite(vaf))) {
  dep <- ifelse(is.na(dep), 100L, dep)
  alt <- as.integer(round(vaf * dep))
}
df$.alt <- alt; df$.dep <- dep; df$.vaf <- ifelse(is.finite(dep) & dep > 0, alt / dep, vaf)
df <- df[is.finite(df$.alt) & is.finite(df$.dep) & df$.dep >= 5L & df$.alt >= 1L, , drop = FALSE]
if (nrow(df) == 0L) fail("No variants with valid alt count and depth >= 5 for CCF estimation.")

# Purity lookup
pur_map <- list()
if (!is.null(opts$purity_table) && nzchar(opts$purity_table) && file.exists(opts$purity_table)) {
  pt <- read_table(opts$purity_table)
  lc <- tolower(colnames(pt))
  s_c <- colnames(pt)[which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]]
  p_c <- colnames(pt)[which(lc %in% c("purity", "cellularity"))[1L]]
  if (!is.na(s_c) && !is.na(p_c)) {
    pur_map <- as.list(setNames(pmin(1, pmax(0.05, as.numeric(pt[[p_c]]))), trimws(as.character(pt[[s_c]]))))
  }
}

# Local CN lookup via GenomicRanges if segments provided
df$.cn <- as.numeric(opts$default_cn)
if (!is.null(opts$segments) && nzchar(opts$segments) && file.exists(opts$segments) && all(c("Chromosome", "Start_Position") %in% colnames(df))) {
  require_pkg("GenomicRanges")
  require_pkg("IRanges")
  sg <- read_table(opts$segments)
  lc <- tolower(colnames(sg))
  s_c <- colnames(sg)[which(lc %in% c("sample", "id", "tumor_sample_barcode"))[1L]]
  ch_c <- colnames(sg)[which(lc %in% c("chrom", "chr", "chromosome"))[1L]]
  st_c <- colnames(sg)[which(lc %in% c("start", "loc.start"))[1L]]
  en_c <- colnames(sg)[which(lc %in% c("end", "loc.end"))[1L]]
  t_c <- colnames(sg)[which(lc %in% c("total_cn", "tcn", "cn"))[1L]]
  if (!any(is.na(c(s_c, ch_c, st_c, en_c, t_c)))) {
    for (sm in unique(as.character(df$Tumor_Sample_Barcode))) {
      m_idx <- which(df$Tumor_Sample_Barcode == sm)
      s_sub <- sg[as.character(sg[[s_c]]) == sm, , drop = FALSE]
      if (nrow(s_sub) > 0L && length(m_idx) > 0L) {
        g1 <- GenomicRanges::GRanges(seqnames = as.character(df$Chromosome[m_idx]),
                                     ranges = IRanges::IRanges(start = as.integer(df$Start_Position[m_idx]), width = 1L))
        g2 <- GenomicRanges::GRanges(seqnames = as.character(s_sub[[ch_c]]),
                                     ranges = IRanges::IRanges(start = as.integer(s_sub[[st_c]]), end = as.integer(s_sub[[en_c]])))
        ov <- GenomicRanges::findOverlaps(g1, g2, select = "first")
        ok <- !is.na(ov)
        df$.cn[m_idx[ok]] <- pmax(1, round(as.numeric(s_sub[[t_c]][ov[ok]])))
      }
    }
  }
}

# Compute CCF = (VAF / purity) * (purity * CN_t + (1 - purity) * 2) / multiplicity
ccf_vec <- numeric(nrow(df))
ci_lo_vec <- numeric(nrow(df))
ci_hi_vec <- numeric(nrow(df))
mult_vec <- integer(nrow(df))
pur_vec <- numeric(nrow(df))

for (i in seq_len(nrow(df))) {
  sm <- as.character(df$Tumor_Sample_Barcode[[i]])
  pur <- if (!is.null(pur_map[[sm]])) pur_map[[sm]] else opts$default_purity
  cn_t <- df$.cn[[i]]
  denom_cn <- pur * cn_t + (1 - pur) * 2
  # Multiplicity MLE m in 1..max(1, cn_t)
  raw_u <- df$.vaf[[i]] * denom_cn / pur
  m_est <- max(1L, min(as.integer(cn_t), as.integer(round(raw_u))))
  ccf <- min(1.5, raw_u / m_est)
  bt <- stats::binom.test(df$.alt[[i]], df$.dep[[i]])
  ci_lo <- (bt$conf.int[[1L]] * denom_cn) / (pur * m_est)
  ci_hi <- min(1.5, (bt$conf.int[[2L]] * denom_cn) / (pur * m_est))
  ccf_vec[[i]] <- ccf; ci_lo_vec[[i]] <- ci_lo; ci_hi_vec[[i]] <- ci_hi; mult_vec[[i]] <- m_est; pur_vec[[i]] <- pur
}

var_df <- data.frame(
  sample = as.character(df$Tumor_Sample_Barcode),
  gene = as.character(df$Hugo_Symbol),
  variant_class = as.character(df$Variant_Classification),
  vaf = round(df$.vaf, 4),
  depth = df$.dep,
  purity = round(pur_vec, 3),
  local_cn = df$.cn,
  multiplicity = mult_vec,
  ccf = round(ccf_vec, 4),
  ccf_ci_low = round(ci_lo_vec, 4),
  ccf_ci_high = round(ci_hi_vec, 4),
  clonality = ifelse(ccf_vec >= opts$clonal_ccf_cutoff & ci_hi_vec >= 0.95, "Clonal", "Subclonal"),
  stringsAsFactors = FALSE
)

# Per-sample summary + Williams et al. (2016) neutral tail R^2 in VAF [0.12, 0.24]
by_s <- split(var_df, var_df$sample)
samp_df <- do.call(rbind, lapply(names(by_s), function(sm) {
  d <- by_s[[sm]]
  sub_w <- sort(d$vaf[d$vaf >= 0.12 & d$vaf <= 0.24], decreasing = TRUE)
  r2_w <- NA_real_
  if (length(sub_w) >= 12L) {
    x_inv <- 1 / sub_w - 1 / 0.24
    y_cum <- seq_along(sub_w)
    r2_w <- round(summary(stats::lm(y_cum ~ x_inv))$r.squared, 4)
  }
  data.frame(
    sample = sm,
    n_variants = nrow(d),
    n_clonal = sum(d$clonality == "Clonal"),
    n_subclonal = sum(d$clonality == "Subclonal"),
    subclonal_frac = round(mean(d$clonality == "Subclonal"), 4),
    williams_neutral_r2 = r2_w,
    stringsAsFactors = FALSE
  )
}))

var_tsv <- file.path(opts$output_dir, "clonality_variants.tsv")
samp_tsv <- file.path(opts$output_dir, "clonality_sample_summary.tsv")
write_tsv(var_df, var_tsv)
write_tsv(samp_df, samp_tsv)

p <- ggplot2::ggplot(var_df, ggplot2::aes(x = pmin(ccf, 1.2), fill = clonality)) +
  ggplot2::geom_histogram(bins = 30, alpha = 0.85, color = "white") +
  ggplot2::geom_vline(xintercept = opts$clonal_ccf_cutoff, linetype = "dashed", color = "#475569") +
  ggplot2::scale_fill_manual(values = c("Clonal" = "#1d6996", "Subclonal" = "#cc503e")) +
  ggplot2::labs(title = "Cancer Cell Fraction (CCF) Clonal Architecture",
                subtitle = sprintf("Clonal: %d | Subclonal: %d (CCF >= %.2f & CI95_high >= 0.95)",
                                   sum(var_df$clonality == "Clonal"), sum(var_df$clonality == "Subclonal"), opts$clonal_ccf_cutoff),
                x = "Cancer Cell Fraction (CCF)", y = "Variant Count", fill = NULL) +
  theme_phi(base_size = 11) + ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "ccf_clonal_architecture.png")
save_ggplot(p, fig_path, width = 8.0, height = 5.4)

art1 <- write_artifact(var_tsv, "gen_clonality", "Variant-Level CCF Clonality Table", inputs = opts$maf)
art2 <- write_artifact(samp_tsv, "gen_clonality", "Sample-Level Clonal Architecture Summary", inputs = opts$maf)

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  n_variants = nrow(var_df),
  n_clonal = sum(var_df$clonality == "Clonal"),
  n_subclonal = sum(var_df$clonality == "Subclonal"),
  variants_tsv = normalizePath(var_tsv, mustWork = FALSE),
  sample_summary_tsv = normalizePath(samp_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
