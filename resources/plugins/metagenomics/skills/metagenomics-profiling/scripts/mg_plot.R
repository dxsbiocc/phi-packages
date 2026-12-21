#!/usr/bin/env Rscript
# mg_plot.R — Publication-grade microbiome Top-N stacked composition barplots (per-sample & group mean)
# and clustered log10 abundance heatmap (EasyAmplicon/EasyMicrobiome style).

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional grouping column for faceted barplot & group-mean barplot"),
  list(flag = "--top_n", dest = "top_n", type = "integer", default = 12L,
       help = "Number of top abundant taxa to show individually (rest collapsed to 'Other')"),
  list(flag = "--heatmap_n", dest = "heatmap_n", type = "integer", default = 30L,
       help = "Number of top taxa for clustered log10 heatmap (default 30)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/composition",
       help = "Output directory")
), description = "Top-N taxonomic composition stacked barplots and clustered log10 abundance heatmap.")

if (is.null(opts$input)) fail("--input is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- if (!is.null(opts$metadata) && nzchar(opts$metadata)) load_metadata(opts$metadata, opts$sample_col) else NULL
if (!is.null(meta)) {
  shared_s <- intersect(colnames(mat), rownames(meta))
  mat <- mat[, shared_s, drop = FALSE]
  meta <- meta[shared_s, , drop = FALSE]
}

rel <- to_relative(mat)
mean_ab <- rowMeans(rel, na.rm = TRUE)
ord <- order(mean_ab, decreasing = TRUE)
top_k <- min(as.integer(opts$top_n), nrow(rel))
top_taxa <- rownames(rel)[head(ord, top_k)]

rel_top <- rel[top_taxa, , drop = FALSE]
if (nrow(rel) > top_k) {
  other_row <- colSums(rel[setdiff(rownames(rel), top_taxa), , drop = FALSE])
  rel_top <- rbind(rel_top, Other = other_row)
}

long_df <- data.frame(
  taxon = rep(rownames(rel_top), times = ncol(rel_top)),
  sample = rep(colnames(rel_top), each = nrow(rel_top)),
  abundance = as.vector(rel_top) * 100,
  stringsAsFactors = FALSE
)
long_df$taxon <- factor(long_df$taxon, levels = rownames(rel_top))
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  long_df$Group <- factor(meta[long_df$sample, opts$group_col])
}

pal_n <- length(levels(long_df$taxon))
cols <- if (pal_n <= length(PHI_PALETTE)) PHI_PALETTE[seq_len(pal_n)] else colorRampPalette(PHI_PALETTE)(pal_n)
if ("Other" %in% levels(long_df$taxon)) cols[which(levels(long_df$taxon) == "Other")] <- "#CBD5E0"

p_bar <- ggplot(long_df, aes(x = sample, y = abundance, fill = taxon)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = cols) +
  labs(title = sprintf("Taxonomic Composition (Top %d Taxa)", top_k), x = NULL, y = "Relative Abundance (%)", fill = "Taxon") +
  theme_phi(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

if ("Group" %in% colnames(long_df)) {
  p_bar <- p_bar + facet_grid(~ Group, scales = "free_x", space = "free_x")
}
bar_png <- file.path(opts$output_dir, "composition_stacked_barplot.png")
save_png(p_bar, bar_png, width = max(8.5, 0.25 * ncol(rel) + 4), height = 5.5)

artifacts <- list(
  stacked_barplot_png = write_artifact(bar_png, tool = "mg_plot.R", title = "Top-N Taxonomic Composition Barplot", inputs = opts$input)
)

# Group-mean stacked barplot
if ("Group" %in% colnames(long_df)) {
  grp_df <- aggregate(abundance ~ Group + taxon, data = long_df, FUN = mean)
  p_grp <- ggplot(grp_df, aes(x = Group, y = abundance, fill = taxon)) +
    geom_col(width = 0.65, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = cols) +
    labs(title = sprintf("Group-Mean Taxonomic Composition (Top %d)", top_k),
         x = opts$group_col, y = "Mean Relative Abundance (%)", fill = "Taxon") +
    theme_phi()
  grp_png <- file.path(opts$output_dir, "composition_group_mean.png")
  save_png(p_grp, grp_png, width = 7.5, height = 5.5)
  artifacts$group_mean_png <- write_artifact(grp_png, tool = "mg_plot.R", title = "Group-Mean Composition Barplot", inputs = opts$input)
}

# Clustered log10 heatmap
hm_k <- min(as.integer(opts$heatmap_n), nrow(rel))
hm_mat <- log10(rel[head(ord, hm_k), , drop = FALSE] + 1e-5)
ann_col <- if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  df_a <- data.frame(Group = factor(meta[colnames(hm_mat), opts$group_col]))
  rownames(df_a) <- colnames(hm_mat)
  df_a
} else NA

hm_png <- file.path(opts$output_dir, "composition_log10_heatmap.png")
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(hm_png, width = 9, height = 7, units = "in", res = 300)
} else {
  png(hm_png, width = 9, height = 7, units = "in", res = 300)
}
pheatmap::pheatmap(
  hm_mat,
  annotation_col = ann_col,
  show_colnames = ncol(hm_mat) <= 40L,
  fontsize_row = 8,
  main = sprintf("Top %d Taxa Abundance Heatmap (log10 Relative Abundance)", hm_k)
)
invisible(dev.off())
artifacts$heatmap_png <- write_artifact(hm_png, tool = "mg_plot.R", title = "Clustered Taxa Heatmap", inputs = opts$input)

emit(list(
  tool = "mg_plot.R",
  n_samples = ncol(rel),
  n_taxa = nrow(rel),
  top_taxa = top_taxa,
  artifacts = artifacts
))
