#!/usr/bin/env Rscript
# mg_network.R — Compositionally-aware CLR Spearman co-occurrence network with BH FDR control,
# igraph Louvain modularity, Zi-Pi keystone taxa classification, and network visualization.

suppressPackageStartupMessages({
  library(igraph)
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV"),
  list(flag = "--min_prevalence", dest = "min_prevalence", type = "double", default = 0.2,
       help = "Minimum sample prevalence fraction to include a taxon (default 0.2)"),
  list(flag = "--max_taxa", dest = "max_taxa", type = "integer", default = 150L,
       help = "Top abundant taxa to include in co-occurrence network (default 150)"),
  list(flag = "--min_abs_r", dest = "min_abs_r", type = "double", default = 0.4,
       help = "Minimum |Spearman rho| on CLR-transformed values (default 0.4)"),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "BH FDR cutoff for edges (default 0.05)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/network",
       help = "Output directory")
), description = "CLR Spearman microbial co-occurrence network, igraph modules, and Zi-Pi keystone taxa.")

if (is.null(opts$input)) fail("--input is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
if (ncol(mat) < 6L) fail("At least 6 samples required for co-occurrence network.")

prev <- rowMeans(mat > 0)
mat <- mat[prev >= opts$min_prevalence, , drop = FALSE]
if (nrow(mat) > opts$max_taxa) {
  ord <- order(rowMeans(to_relative(mat)), decreasing = TRUE)
  mat <- mat[head(ord, as.integer(opts$max_taxa)), , drop = FALSE]
}
if (nrow(mat) < 3L) fail("Fewer than 3 taxa pass prevalence filter.")

# CLR transform before Spearman correlation to mitigate compositional closure bias
clr_m <- clr_transform(mat)
n_samp <- ncol(clr_m)
cor_mat <- suppressWarnings(cor(t(clr_m), method = "spearman", use = "pairwise.complete.obs"))
cor_mat[!is.finite(cor_mat)] <- 0

ut <- which(upper.tri(cor_mat), arr.ind = TRUE)
r_vals <- cor_mat[ut]
r_clip <- pmax(pmin(r_vals, 0.999999), -0.999999)
t_stat <- r_clip * sqrt((n_samp - 2) / (1 - r_clip^2))
p_vals <- 2 * pt(-abs(t_stat), df = n_samp - 2)
fdr_vals <- p.adjust(p_vals, method = "BH")

edge_all <- data.frame(
  from = rownames(cor_mat)[ut[, 1L]],
  to = colnames(cor_mat)[ut[, 2L]],
  rho = round(r_vals, 4),
  pvalue = signif(p_vals, 4),
  fdr = signif(fdr_vals, 4),
  sign = ifelse(r_vals >= 0, "positive", "negative"),
  stringsAsFactors = FALSE
)
edges_sig <- edge_all[edge_all$fdr <= opts$fdr_cutoff & abs(edge_all$rho) >= opts$min_abs_r, , drop = FALSE]
edges_sig <- edges_sig[order(edges_sig$fdr, -abs(edges_sig$rho)), , drop = FALSE]

edges_tsv <- file.path(opts$output_dir, "network_edges.tsv")
data.table::fwrite(edges_sig, edges_tsv, sep = "\t")

nodes_df <- data.frame(taxon = character(0), degree = integer(0), module = integer(0),
                       Zi = numeric(0), Pi = numeric(0), role = character(0), stringsAsFactors = FALSE)
modularity_val <- NA_real_

artifacts <- list(
  edges_tsv = write_artifact(edges_tsv, tool = "mg_network.R", title = "Microbial Co-occurrence Network Edges", inputs = opts$input)
)

if (nrow(edges_sig) > 0L) {
  g <- igraph::graph_from_data_frame(edges_sig[, c("from", "to")], directed = FALSE)
  igraph::E(g)$weight <- abs(edges_sig$rho)
  igraph::E(g)$sign <- edges_sig$sign
  comm <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight)
  modularity_val <- round(igraph::modularity(comm), 4)
  mem <- igraph::membership(comm)
  deg <- igraph::degree(g)

  # Compute within-module degree Zi and among-module participation coefficient Pi
  vnames <- igraph::V(g)$name
  adj <- igraph::as_adjacency_matrix(g, sparse = FALSE)
  zi_vec <- numeric(length(vnames))
  pi_vec <- numeric(length(vnames))
  for (i in seq_along(vnames)) {
    mi <- mem[[i]]
    same_m <- which(mem == mi)
    ki_s <- sum(adj[i, same_m])
    # Mean and SD of within-module degree across nodes in module mi
    k_in_m <- rowSums(adj[same_m, same_m, drop = FALSE])
    sd_m <- sd(k_in_m)
    zi_vec[[i]] <- if (is.finite(sd_m) && sd_m > 0) (ki_s - mean(k_in_m)) / sd_m else 0
    # Pi = 1 - sum_s (k_is / k_i)^2
    ki_tot <- deg[[i]]
    if (ki_tot > 0) {
      k_by_mod <- tapply(adj[i, ], mem, sum)
      pi_vec[[i]] <- 1 - sum((k_by_mod / ki_tot)^2)
    } else {
      pi_vec[[i]] <- 0
    }
  }
  roles <- ifelse(zi_vec >= 2.5 & pi_vec >= 0.62, "network_hub",
           ifelse(zi_vec >= 2.5 & pi_vec < 0.62, "module_hub",
           ifelse(zi_vec < 2.5 & pi_vec >= 0.62, "connector", "peripheral")))

  nodes_df <- data.frame(
    taxon = vnames,
    degree = as.integer(deg),
    module = as.integer(mem),
    Zi = round(zi_vec, 4),
    Pi = round(pi_vec, 4),
    role = roles,
    stringsAsFactors = FALSE
  )
  nodes_df <- nodes_df[order(-nodes_df$degree, -nodes_df$Pi), , drop = FALSE]
  nodes_tsv <- file.path(opts$output_dir, "network_nodes_zipi.tsv")
  data.table::fwrite(nodes_df, nodes_tsv, sep = "\t")
  artifacts$nodes_tsv <- write_artifact(nodes_tsv, tool = "mg_network.R",
                                        title = "Microbial Network Nodes & Zi-Pi Keystone Roles", inputs = opts$input)

  # Zi-Pi keystone plot
  p_zipi <- ggplot(nodes_df, aes(x = Pi, y = Zi, color = role, size = degree)) +
    geom_point(alpha = 0.85) +
    geom_vline(xintercept = 0.62, linetype = "dashed", color = "#4A5568") +
    geom_hline(yintercept = 2.5, linetype = "dashed", color = "#4A5568") +
    scale_color_manual(values = c(network_hub = "#C0392B", module_hub = "#E67E22", connector = "#1E8449", peripheral = "#5D6D7E")) +
    labs(
      title = "Microbial Co-occurrence Network Zi-Pi Keystone Plot",
      subtitle = sprintf("Nodes = %d | Edges = %d | Louvain Modularity = %.3f", nrow(nodes_df), nrow(edges_sig), modularity_val),
      x = "Among-module connectivity (Pi)", y = "Within-module degree (Zi)", color = "Role", size = "Degree"
    ) +
    theme_phi()
  zipi_png <- file.path(opts$output_dir, "network_zipi_keystone.png")
  save_png(p_zipi, zipi_png, width = 8, height = 5.8)
  artifacts$zipi_png <- write_artifact(zipi_png, tool = "mg_network.R",
                                       title = "Zi-Pi Keystone Taxa Plot", inputs = opts$input)
}

emit(list(
  tool = "mg_network.R",
  n_samples = n_samp,
  n_taxa_tested = nrow(mat),
  n_sig_edges = nrow(edges_sig),
  n_nodes = nrow(nodes_df),
  louvain_modularity = modularity_val,
  keystone_taxa = head(nodes_df$taxon[nodes_df$role != "peripheral"], 10L),
  artifacts = artifacts
))
