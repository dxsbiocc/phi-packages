#!/usr/bin/env Rscript
# prot_network.R — Protein co-abundance correlation network powered by igraph
# (Louvain community detection + weighted hub strength/betweenness) and clustered
# correlation heatmap via pheatmap.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("igraph")
require_pkg("pheatmap")

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--de_table", dest = "de_table", type = "character", default = NULL),
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL),
  list(flag = "--top_n", dest = "top_n", type = "integer", default = 80L),
  list(flag = "--method", dest = "method", type = "character", default = "spearman"),
  list(flag = "--min_abs_corr", dest = "min_abs_corr", type = "double", default = 0.7),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Protein co-abundance correlation network (igraph) and clustered heatmap")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$input)
det <- detect_prot_columns(df, opts$id_col)
mat <- as.matrix(apply(df[, det$sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
rownames(mat) <- make.unique(trimws(as.character(df[[det$id_col]])))
colnames(mat) <- det$clean_names

top_n <- max(5L, min(250L, as.integer(opts$top_n)))
sel <- NULL
if (!is.null(opts$de_table) && nzchar(opts$de_table) && file.exists(opts$de_table)) {
  de <- read_table(opts$de_table)
  cand <- intersect(as.character(de[[1L]]), rownames(mat))
  sel <- head(cand, top_n)
}
if (is.null(sel) || length(sel) < 5L) {
  rv <- apply(mat, 1L, stats::var, na.rm = TRUE)
  sel <- rownames(mat)[order(rv, decreasing = TRUE)[seq_len(min(top_n, sum(is.finite(rv) & rv > 0)))]]
}
sub_m <- mat[sel, , drop = FALSE]
n_s <- ncol(sub_m)
if (n_s < 4L) fail("Need >= 4 samples to compute co-abundance correlations.")

cmat <- stats::cor(t(sub_m), use = "pairwise.complete.obs", method = opts$method)
ut <- which(upper.tri(cmat), arr.ind = TRUE)
r_vals <- cmat[ut]
# Exact t-approximation for correlation p-value
t_vals <- r_vals * sqrt((n_s - 2) / pmax(1e-12, 1 - r_vals^2))
p_vals <- 2 * stats::pt(abs(t_vals), df = n_s - 2, lower.tail = FALSE)
fdr_vals <- stats::p.adjust(p_vals, method = "BH")

edge_df <- data.frame(
  protein_a = rownames(cmat)[ut[, 1L]],
  protein_b = rownames(cmat)[ut[, 2L]],
  corr = round(r_vals, 4),
  abs_corr = round(abs(r_vals), 4),
  pvalue = signif(p_vals, 4),
  fdr = signif(fdr_vals, 4),
  stringsAsFactors = FALSE
)
edge_df <- edge_df[is.finite(edge_df$corr) & edge_df$abs_corr >= opts$min_abs_corr & edge_df$fdr < opts$fdr, , drop = FALSE]
edge_df <- edge_df[order(-edge_df$abs_corr), , drop = FALSE]
edge_tsv <- file.path(opts$output_dir, "coabundance_edges.tsv")
write_tsv(edge_df, edge_tsv)

# igraph Louvain modules & hub metrics
hub_df <- data.frame()
if (nrow(edge_df) > 0L) {
  g <- igraph::graph_from_data_frame(edge_df[, c("protein_a", "protein_b")], directed = FALSE)
  igraph::E(g)$weight <- edge_df$abs_corr
  cl <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight)
  hub_df <- data.frame(
    protein = igraph::V(g)$name,
    module = as.integer(igraph::membership(cl)),
    degree = as.integer(igraph::degree(g)),
    weighted_strength = round(as.numeric(igraph::strength(g, weights = igraph::E(g)$weight)), 4),
    betweenness = round(as.numeric(igraph::betweenness(g, weights = 1 / pmax(0.01, igraph::E(g)$weight))), 4),
    stringsAsFactors = FALSE
  )
  hub_df <- hub_df[order(-hub_df$weighted_strength), , drop = FALSE]
}
hub_tsv <- file.path(opts$output_dir, "protein_hubs.tsv")
write_tsv(hub_df, hub_tsv)

# Clustered correlation heatmap
cmat_clean <- cmat; cmat_clean[!is.finite(cmat_clean)] <- 0
fig_path <- file.path(opts$output_dir, "coabundance_heatmap.png")
open_png_device(fig_path, width = 8.4, height = 7.8, res = 300)
pheatmap::pheatmap(
  cmat_clean,
  color = grDevices::colorRampPalette(c("#1d6996", "white", "#cc503e"))(100),
  breaks = seq(-1, 1, length.out = 101),
  show_rownames = nrow(cmat_clean) <= 50L,
  show_colnames = nrow(cmat_clean) <= 50L,
  main = paste0("Protein Co-Abundance Correlation (", opts$method, ", n=", nrow(cmat_clean), ")")
)
grDevices::dev.off()

art1 <- write_artifact(edge_tsv, "prot_network", "Co-Abundance Network Edges", inputs = opts$input)
art2 <- write_artifact(hub_tsv, "prot_network", "Protein Network Hubs & Modules", inputs = opts$input)

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  n_proteins_analyzed = nrow(sub_m),
  n_edges = nrow(edge_df),
  n_hub_nodes = nrow(hub_df),
  edges_tsv = normalizePath(edge_tsv, mustWork = FALSE),
  hubs_tsv = normalizePath(hub_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
