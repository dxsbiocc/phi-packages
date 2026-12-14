#!/usr/bin/env Rscript
# mg_unifrac.R — Exact Weighted, Unweighted, and Generalized UniFrac (GUniFrac + ape)
# with PCoA, vegan::adonis2 PERMANOVA, and vegan::betadisper PERMDISP for 16S/ITS amplicons.

suppressPackageStartupMessages({
  library(GUniFrac)
  library(ape)
  library(vegan)
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--asv_table", dest = "asv_table", type = "character", default = NULL,
       help = "ASV/OTU x sample integer count matrix TSV/CSV"),
  list(flag = "--tree", dest = "tree", type = "character", default = NULL,
       help = "Rooted Newick phylogenetic tree (.nwk/.tre) from nf-core/ampliseq or QIIME 2"),
  list(flag = "--metric", dest = "metric", type = "character", default = "weighted",
       help = "Primary UniFrac metric for ordination/PERMANOVA: weighted|unweighted|generalized"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional grouping column for PERMANOVA/PERMDISP & PCoA coloring"),
  list(flag = "--permutations", dest = "permutations", type = "integer", default = 999L,
       help = "Permutation count for adonis2 & betadisper (default 999)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/unifrac",
       help = "Output directory")
), description = "Weighted, Unweighted, and Generalized UniFrac beta diversity via GUniFrac & vegan.")

if (is.null(opts$asv_table) || is.null(opts$tree)) fail("--asv_table and --tree are required.")
if (!file.exists(opts$tree)) fail(paste0("Tree file not found: ", opts$tree))
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$asv_table)
tr <- ape::read.tree(opts$tree)
if (!ape::is.rooted(tr)) {
  info("Input tree is unrooted; applying midpoint rooting via longest tip.")
  tr <- ape::root(tr, outgroup = tr$tip.label[[1L]], resolve.root = TRUE)
}

meta <- if (!is.null(opts$metadata) && nzchar(opts$metadata)) load_metadata(opts$metadata, opts$sample_col) else NULL
if (!is.null(meta)) {
  shared_s <- intersect(colnames(mat), rownames(meta))
  mat <- mat[, shared_s, drop = FALSE]
  meta <- meta[shared_s, , drop = FALSE]
}

matched_asvs <- intersect(rownames(mat), tr$tip.label)
if (length(matched_asvs) < 3L) {
  fail(paste0("Only ", length(matched_asvs), " ASVs matched tree tip labels. Verify ASV IDs match the Newick tree."))
}
mat_m <- mat[matched_asvs, , drop = FALSE]
tr_pruned <- ape::keep.tip(tr, matched_asvs)

# GUniFrac expects samples x ASVs matrix
unifracs <- GUniFrac::GUniFrac(t(mat_m), tr_pruned, alpha = c(0, 0.5, 1))$unifracs
d_w <- unifracs[, , "d_1"]
d_u <- unifracs[, , "d_UW"]
d_g <- unifracs[, , "d_0.5"]

w_tsv <- file.path(opts$output_dir, "weighted_unifrac.tsv")
u_tsv <- file.path(opts$output_dir, "unweighted_unifrac.tsv")
g_tsv <- file.path(opts$output_dir, "generalized_unifrac_a05.tsv")
for (pair in list(list(d_w, w_tsv), list(d_u, u_tsv), list(d_g, g_tsv))) {
  m_out <- pair[[1L]]
  data.table::fwrite(cbind(data.frame(sample = rownames(m_out), stringsAsFactors = FALSE), as.data.frame(m_out)),
                     pair[[2L]], sep = "\t")
}

m_sel <- tolower(opts$metric)
d_primary <- if (m_sel == "unweighted") as.dist(d_u) else if (m_sel == "generalized") as.dist(d_g) else as.dist(d_w)

pcoa <- cmdscale(d_primary, k = 2L, eig = TRUE)
eig_pos <- pmax(pcoa$eig, 0)
pct <- 100 * eig_pos[1:2] / sum(eig_pos)
coords <- data.frame(sample = rownames(as.matrix(d_primary)), Axis1 = pcoa$points[, 1L], Axis2 = pcoa$points[, 2L], stringsAsFactors = FALSE)

permanova_res <- NULL
permdisp_res <- NULL
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  coords$Group <- factor(meta[coords$sample, opts$group_col])
  if (nlevels(coords$Group) >= 2L) {
    set.seed(42L)
    ad <- vegan::adonis2(d_primary ~ Group, data = coords, permutations = as.integer(opts$permutations))
    permanova_res <- list(R2 = round(ad$R2[[1L]], 4), F = round(ad$F[[1L]], 4), pvalue = signif(ad$`Pr(>F)`[[1L]], 4))
    bd <- vegan::betadisper(d_primary, coords$Group)
    bd_p <- vegan::permutest(bd, permutations = as.integer(opts$permutations))
    permdisp_res <- list(F = round(bd_p$tab$F[[1L]], 4), pvalue = signif(bd_p$tab$`Pr(>F)`[[1L]], 4))
  }
}

p <- if ("Group" %in% colnames(coords)) {
  ggplot(coords, aes(x = Axis1, y = Axis2, color = Group)) +
    geom_point(size = 2.8, alpha = 0.9) +
    stat_ellipse(level = 0.68, linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = PHI_PALETTE)
} else {
  ggplot(coords, aes(x = Axis1, y = Axis2)) + geom_point(size = 2.8, color = "#1B4F72", alpha = 0.9)
}
p <- p +
  labs(
    title = sprintf("Amplicon %s UniFrac PCoA", tools::toTitleCase(m_sel)),
    subtitle = paste0("Matched ASVs: ", length(matched_asvs), " / ", nrow(mat),
                      if (!is.null(permanova_res)) sprintf(" | PERMANOVA R2=%.3f (p=%.3g) | PERMDISP p=%.3g",
                                                           permanova_res$R2, permanova_res$pvalue, permdisp_res$pvalue) else ""),
    x = sprintf("PCoA1 (%.1f%%)", pct[[1L]]), y = sprintf("PCoA2 (%.1f%%)", pct[[2L]])
  ) +
  theme_phi()

png_path <- file.path(opts$output_dir, paste0("unifrac_", m_sel, "_pcoa.png"))
save_png(p, png_path, width = 8, height = 5.5)

emit(list(
  tool = "mg_unifrac.R",
  metric = m_sel,
  n_samples = ncol(mat_m),
  n_asvs_total = nrow(mat),
  n_asvs_matched = length(matched_asvs),
  permanova = permanova_res,
  permdisp = permdisp_res,
  artifacts = list(
    weighted_unifrac_tsv = write_artifact(w_tsv, tool = "mg_unifrac.R", title = "Weighted UniFrac Distance Matrix", inputs = c(opts$asv_table, opts$tree)),
    unweighted_unifrac_tsv = write_artifact(u_tsv, tool = "mg_unifrac.R", title = "Unweighted UniFrac Distance Matrix", inputs = c(opts$asv_table, opts$tree)),
    generalized_unifrac_tsv = write_artifact(g_tsv, tool = "mg_unifrac.R", title = "Generalized UniFrac (alpha=0.5) Matrix", inputs = c(opts$asv_table, opts$tree)),
    pcoa_png = write_artifact(png_path, tool = "mg_unifrac.R", title = "UniFrac PCoA Plot", inputs = c(opts$asv_table, opts$tree))
  )
))
