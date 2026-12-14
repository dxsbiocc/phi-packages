#!/usr/bin/env Rscript
# mg_differential.R — Compositionally-aware microbiome differential abundance using
# ANCOMBC::ancombc2 (counts), Maaslin2::Maaslin2 (multivariable fixed/random effects),
# ALDEx2::aldex (counts), or Wilcoxon/KW fallback + volcano & effect-size plots.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Primary exposure/group column in metadata"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Optional comma-separated confounding covariates (used by ancombc2 & maaslin2)"),
  list(flag = "--random_effects", dest = "random_effects", type = "character", default = NULL,
       help = "Optional comma-separated random effects (e.g. subject_id for maaslin2)"),
  list(flag = "--reference_level", dest = "reference_level", type = "character", default = NULL,
       help = "Reference level of group_col (optional)"),
  list(flag = "--method", dest = "method", type = "character", default = "maaslin2",
       help = "DA method: maaslin2|ancombc2|aldex2|wilcoxon (default maaslin2)"),
  list(flag = "--min_prevalence", dest = "min_prevalence", type = "double", default = 0.1,
       help = "Minimum sample prevalence fraction to retain a taxon (default 0.1)"),
  list(flag = "--max_taxa", dest = "max_taxa", type = "integer", default = 1000L,
       help = "Cap top abundant taxa tested for fast local execution (default 1000)"),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "BH FDR / q-value significance threshold (default 0.05)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/differential",
       help = "Output directory")
), description = "Compositionally-aware microbiome differential abundance (MaAsLin2 / ANCOM-BC2 / ALDEx2 / Wilcoxon).")

if (is.null(opts$input) || is.null(opts$metadata) || is.null(opts$group_col)) {
  fail("--input, --metadata, and --group_col are required.")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- load_metadata(opts$metadata, opts$sample_col)
shared_s <- intersect(colnames(mat), rownames(meta))
if (length(shared_s) < 6L) fail("At least 6 matched samples required for differential abundance.")

mat <- mat[, shared_s, drop = FALSE]
meta <- meta[shared_s, , drop = FALSE]
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col '", opts$group_col, "' not found in metadata."))

# Prevalence filter + local-host taxa cap
prev <- rowMeans(mat > 0)
mat <- mat[prev >= opts$min_prevalence, , drop = FALSE]
if (nrow(mat) > as.integer(opts$max_taxa)) {
  ord_ab <- order(rowMeans(to_relative(mat)), decreasing = TRUE)
  mat <- mat[head(ord_ab, as.integer(opts$max_taxa)), , drop = FALSE]
}
if (nrow(mat) < 2L) fail("Fewer than 2 taxa pass --min_prevalence filter.")

vkind <- infer_value_kind(mat)
method <- tolower(opts$method)
covs <- intersect(split_csv_arg(opts$covariates), colnames(meta))
rands <- intersect(split_csv_arg(opts$random_effects), colnames(meta))

grp_vec <- factor(as.character(meta[[opts$group_col]]))
if (!is.null(opts$reference_level) && opts$reference_level %in% levels(grp_vec)) {
  grp_vec <- relevel(grp_vec, ref = opts$reference_level)
}
meta[[opts$group_col]] <- grp_vec

res_df <- NULL

if (method == "ancombc2") {
  if (vkind != "counts") fail("ANCOM-BC2 requires integer read counts (detected non-count matrix). Use --method maaslin2 for relative abundances.")
  require_pkg("ANCOMBC")
  require_pkg("phyloseq")
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(round(pmax(mat, 0)), taxa_are_rows = TRUE),
    phyloseq::sample_data(meta)
  )
  fix_f <- paste(c(opts$group_col, setdiff(covs, opts$group_col)), collapse = " + ")
  out_abc <- ANCOMBC::ancombc2(
    data = ps, fix_formula = fix_f, p_adj_method = "BH",
    prv_cut = opts$min_prevalence, lib_cut = 0, s0_perc = 0.05,
    pseudo_sens = FALSE, struc_zero = FALSE,
    alpha = opts$fdr_cutoff, n_cl = 1L, verbose = FALSE
  )
  tab <- out_abc$res
  lfc_cols <- grep(paste0("^lfc_", opts$group_col), colnames(tab), value = TRUE)
  p_cols <- grep(paste0("^p_", opts$group_col), colnames(tab), value = TRUE)
  q_cols <- grep(paste0("^q_", opts$group_col), colnames(tab), value = TRUE)
  c1 <- lfc_cols[[1L]]; p1 <- p_cols[[1L]]; q1 <- q_cols[[1L]]
  res_df <- data.frame(
    taxon = tab$taxon,
    effect = as.numeric(tab[[c1]]),
    pvalue = as.numeric(tab[[p1]]),
    fdr = as.numeric(tab[[q1]]),
    contrast = sub("^lfc_", "", c1),
    stringsAsFactors = FALSE
  )
} else if (method == "maaslin2") {
  require_pkg("Maaslin2")
  m_dir <- file.path(opts$output_dir, "maaslin2_raw")
  fixed_eff <- unique(c(opts$group_col, covs))
  ref_arg <- if (!is.null(opts$reference_level) && nzchar(opts$reference_level)) {
    paste0(opts$group_col, ",", opts$reference_level)
  } else NULL
  fit <- Maaslin2::Maaslin2(
    input_data = as.data.frame(t(to_relative(mat))),
    input_metadata = meta,
    output = m_dir,
    fixed_effects = fixed_eff,
    random_effects = if (length(rands) > 0L) rands else NULL,
    reference = ref_arg,
    normalization = "NONE",
    transform = "LOG",
    min_prevalence = opts$min_prevalence,
    plot_heatmap = FALSE,
    plot_scatter = FALSE
  )
  ar <- fit$results
  ar <- ar[ar$metadata == opts$group_col, , drop = FALSE]
  res_df <- data.frame(
    taxon = as.character(ar$feature),
    effect = as.numeric(ar$coef),
    stderr = as.numeric(ar$stderr),
    pvalue = as.numeric(ar$pval),
    fdr = as.numeric(ar$qval),
    contrast = paste0(ar$metadata, "_", ar$value),
    stringsAsFactors = FALSE
  )
} else if (method == "aldex2") {
  if (vkind != "counts") fail("ALDEx2 requires integer counts. Use --method maaslin2 for relative abundances.")
  if (nlevels(grp_vec) != 2L) fail("ALDEx2 two-group mode requires exactly 2 levels in group_col.")
  require_pkg("ALDEx2")
  set.seed(42L)
  ald <- ALDEx2::aldex(round(pmax(mat, 0)), conditions = as.character(grp_vec), mc.samples = 128L, test = "t", effect = TRUE)
  res_df <- data.frame(
    taxon = rownames(ald),
    effect = as.numeric(ald$effect),
    diff_btw = as.numeric(ald$diff.btw),
    pvalue = as.numeric(ald$wi.ep),
    fdr = as.numeric(ald$wi.eBH),
    contrast = paste(levels(grp_vec), collapse = "_vs_"),
    stringsAsFactors = FALSE
  )
} else {
  # Non-parametric Wilcoxon (2 groups) or Kruskal-Wallis (>2 groups) on relative abundances
  rel_m <- to_relative(mat)
  rows <- lapply(rownames(rel_m), function(tx) {
    v <- rel_m[tx, ]
    if (nlevels(grp_vec) == 2L) {
      wt <- suppressWarnings(wilcox.test(v ~ grp_vec))
      g1 <- mean(v[grp_vec == levels(grp_vec)[[1L]]])
      g2 <- mean(v[grp_vec == levels(grp_vec)[[2L]]])
      eff <- log2((g2 + 1e-6) / (g1 + 1e-6))
      data.frame(taxon = tx, effect = eff, pvalue = wt$p.value, contrast = paste0(levels(grp_vec)[[2L]], "_vs_", levels(grp_vec)[[1L]]), stringsAsFactors = FALSE)
    } else {
      kw <- kruskal.test(v ~ grp_vec)
      data.frame(taxon = tx, effect = unname(kw$statistic), pvalue = kw$p.value, contrast = "multi_group_KW", stringsAsFactors = FALSE)
    }
  })
  res_df <- do.call(rbind, rows)
  res_df$fdr <- p.adjust(res_df$pvalue, method = "BH")
}

res_df <- res_df[order(res_df$fdr, -abs(res_df$effect)), , drop = FALSE]
res_df$significant <- is.finite(res_df$fdr) & res_df$fdr <= opts$fdr_cutoff

out_tsv <- file.path(opts$output_dir, paste0("da_", method, "_results.tsv"))
data.table::fwrite(res_df, out_tsv, sep = "\t")

# Volcano plot
plot_df <- res_df[is.finite(res_df$effect) & is.finite(res_df$fdr), , drop = FALSE]
plot_df$neg_log10_fdr <- -log10(pmax(plot_df$fdr, 1e-50))
plot_df$status <- ifelse(!plot_df$significant, "NS", ifelse(plot_df$effect > 0, "Enriched", "Depleted"))
lbl_df <- head(plot_df[plot_df$significant, , drop = FALSE], 15L)

p_vol <- ggplot(plot_df, aes(x = effect, y = neg_log10_fdr, color = status)) +
  geom_point(alpha = 0.8, size = 2.0) +
  geom_hline(yintercept = -log10(opts$fdr_cutoff), linetype = "dashed", color = "#4A5568", linewidth = 0.5) +
  ggrepel::geom_text_repel(data = lbl_df, aes(label = taxon), size = 3.0, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = c(Enriched = "#C0392B", Depleted = "#1B4F72", NS = "#CBD5E0")) +
  labs(
    title = sprintf("Microbiome Differential Abundance (%s)", toupper(method)),
    subtitle = sprintf("Group: %s | Significant (FDR <= %.2f): %d / %d taxa",
                       opts$group_col, opts$fdr_cutoff, sum(res_df$significant, na.rm = TRUE), nrow(res_df)),
    x = "Effect Size / Log-Fold Change", y = "-log10(FDR)", color = NULL
  ) +
  theme_phi()
vol_png <- file.path(opts$output_dir, paste0("da_", method, "_volcano.png"))
save_png(p_vol, vol_png, width = 8.5, height = 5.8)

emit(list(
  tool = "mg_differential.R",
  method = method,
  value_kind = vkind,
  n_samples = ncol(mat),
  n_taxa_tested = nrow(res_df),
  n_significant = as.integer(sum(res_df$significant, na.rm = TRUE)),
  top_taxa = head(res_df$taxon[res_df$significant], 10L),
  artifacts = list(
    da_results_tsv = write_artifact(out_tsv, tool = "mg_differential.R",
                                    title = paste0("Differential Abundance Results (", method, ")"),
                                    inputs = c(opts$input, opts$metadata)),
    volcano_png = write_artifact(vol_png, tool = "mg_differential.R",
                                 title = paste0("Differential Abundance Volcano (", method, ")"),
                                 inputs = c(opts$input, opts$metadata))
  )
))
