#!/usr/bin/env Rscript
# mg_mag_tree.R — Parse GTDB-Tk classify.tree via ape::read.tree, compute pairwise patristic
# distance matrix + nearest GTDB reference per MAG, and render a ggtree phylogenetic figure.

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--tree", dest = "tree", type = "character", default = NULL,
       help = "GTDB-Tk classify.tree or rooted Newick phylogenetic tree"),
  list(flag = "--mag_ids", dest = "mag_ids", type = "character", default = NULL,
       help = "Optional comma-separated MAG tip IDs to focus on (defaults to non-RS/GB tips)"),
  list(flag = "--max_plot_tips", dest = "max_plot_tips", type = "integer", default = 120L,
       help = "Maximum tips to render in ggtree figure (default 120)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mag_tree",
       help = "Output directory")
), description = "GTDB-Tk phylogenetic patristic distances, nearest references, and ggtree visualization.")

if (is.null(opts$tree) || !file.exists(opts$tree)) fail("--tree is required and must exist.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

tr <- ape::read.tree(opts$tree)
tips <- tr$tip.label
mag_tips <- split_csv_arg(opts$mag_ids)
if (length(mag_tips) == 0L) {
  mag_tips <- tips[!grepl("^(RS_|GB_|GCF_|GCA_)", tips)]
}
mag_tips <- intersect(mag_tips, tips)
if (length(mag_tips) == 0L) mag_tips <- tips

# Prune to MAGs + nearest references if tree is huge
sub_tips <- if (length(tips) > 500L) {
  # Keep MAG tips + up to 300 reference tips for tractable cophenetic matrix
  refs <- setdiff(tips, mag_tips)
  unique(c(mag_tips, head(refs, 300L)))
} else tips

tr_sub <- if (length(sub_tips) < length(tips)) ape::keep.tip(tr, sub_tips) else tr
pat <- ape::cophenetic.phylo(tr_sub)

# Nearest reference per MAG
ref_tips <- setdiff(rownames(pat), mag_tips)
nn_rows <- lapply(mag_tips, function(m) {
  if (length(ref_tips) > 0L) {
    d_ref <- pat[m, ref_tips]
    best <- names(which.min(d_ref))
    data.frame(mag_id = m, nearest_ref = best, patristic_distance = round(min(d_ref), 5), stringsAsFactors = FALSE)
  } else {
    d_other <- pat[m, setdiff(rownames(pat), m)]
    best <- if (length(d_other) > 0L) names(which.min(d_other)) else NA_character_
    data.frame(mag_id = m, nearest_ref = best, patristic_distance = if (length(d_other) > 0L) round(min(d_other), 5) else NA_real_, stringsAsFactors = FALSE)
  }
})
nn_df <- do.call(rbind, nn_rows)
nn_tsv <- file.path(opts$output_dir, "mag_nearest_references.tsv")
data.table::fwrite(nn_df, nn_tsv, sep = "\t")

# Pairwise MAG patristic distance matrix
mag_pat <- pat[mag_tips, mag_tips, drop = FALSE]
pat_tsv <- file.path(opts$output_dir, "mag_patristic_distances.tsv")
data.table::fwrite(cbind(data.frame(mag_id = rownames(mag_pat), stringsAsFactors = FALSE), as.data.frame(mag_pat)),
                   pat_tsv, sep = "\t")

artifacts <- list(
  nearest_refs_tsv = write_artifact(nn_tsv, tool = "mg_mag_tree.R", title = "MAG Nearest GTDB Reference Table", inputs = opts$tree),
  patristic_tsv = write_artifact(pat_tsv, tool = "mg_mag_tree.R", title = "MAG Pairwise Patristic Distance Matrix", inputs = opts$tree)
)

# Render phylogenetic tree with ggtree (or ape fallback)
plot_tips <- head(mag_tips, as.integer(opts$max_plot_tips))
if (length(plot_tips) >= 3L) {
  tr_plot <- ape::keep.tip(tr_sub, plot_tips)
  tree_png <- file.path(opts$output_dir, "mag_phylogenetic_tree.png")
  if (requireNamespace("ggtree", quietly = TRUE)) {
    p_tr <- ggtree::ggtree(tr_plot, layout = "circular", color = "#1B4F72", linewidth = 0.5) +
      ggtree::geom_tiplab(size = 2.4) +
      labs(title = sprintf("MAG Phylogenetic Tree (n = %d MAGs)", length(plot_tips))) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5))
    save_png(p_tr, tree_png, width = 9, height = 9)
  } else {
    if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(tree_png, width = 9, height = 9, units = "in", res = 300)
    else png(tree_png, width = 9, height = 9, units = "in", res = 300)
    plot(tr_plot, type = "fan", cex = 0.65, main = sprintf("MAG Phylogenetic Tree (n = %d MAGs)", length(plot_tips)))
    invisible(dev.off())
  }
  artifacts$tree_png <- write_artifact(tree_png, tool = "mg_mag_tree.R", title = "MAG Phylogenetic Tree", inputs = opts$tree)
}

emit(list(
  tool = "mg_mag_tree.R",
  n_tree_tips_total = length(tips),
  n_mags_analyzed = length(mag_tips),
  artifacts = artifacts
))
