# Diffusion Map, Diffusion Pseudotime (Haghverdi et al. 2016) & PAGA-like cluster graph (Wolf et al. 2019).
# Pseudotime orders cells along a relative transition rank rooted in a biologically chosen cluster.
need("ggplot2", "Matrix", "igraph")

gcol <- if (!is.null(group_by) && nzchar(group_by)) group_by else "seurat_clusters"
if (!(gcol %in% colnames(obj[[]]))) {
  stop(sprintf("group column '%s' not in metadata; available: %s", gcol, paste(colnames(obj[[]]), collapse = ", ")), call. = FALSE)
}
if (!("pca" %in% SeuratObject::Reductions(obj))) {
  stop("no 'pca' reduction found; run sc_preprocess or sc_integrate before sc_trajectory", call. = FALSE)
}

n_cells <- ncol(obj)
if (n_cells < 8L) stop("need >= 8 cells for diffusion pseudotime", call. = FALSE)

pca_emb <- Seurat::Embeddings(obj, "pca")
dims_cap <- if (exists("dims") && !is.null(dims)) as.integer(dims) else ncol(pca_emb)
dims_use <- seq_len(max(2L, min(dims_cap, ncol(pca_emb))))
X_pca <- as.matrix(pca_emb[, dims_use, drop = FALSE])

levels_grp <- sorted_levels(obj[[]][[gcol]])
if (is.null(root_cluster) || !nzchar(root_cluster)) {
  root_cluster <- levels_grp[[1]]
} else if (!(root_cluster %in% levels_grp)) {
  stop(sprintf("root_cluster '%s' not found in %s (available: %s)", root_cluster, gcol, paste(levels_grp, collapse = ", ")), call. = FALSE)
}

k_nn <- min(15L, n_cells - 1L)
k_loc <- min(7L, k_nn)

if (have("RANN") && n_cells > 30L) {
  nn <- RANN::nn2(X_pca, k = k_nn + 1L)
  nn_idx <- nn$nn.idx[, -1L, drop = FALSE]
  nn_dist <- nn$nn.dists[, -1L, drop = FALSE]
} else {
  dmat <- as.matrix(stats::dist(X_pca))
  nn_idx <- matrix(0L, nrow = n_cells, ncol = k_nn)
  nn_dist <- matrix(0, nrow = n_cells, ncol = k_nn)
  for (i in seq_len(n_cells)) {
    ord <- order(dmat[i, ])
    ord <- ord[ord != i][seq_len(k_nn)]
    nn_idx[i, ] <- ord
    nn_dist[i, ] <- dmat[i, ord]
  }
}

sigma <- pmax(nn_dist[, k_loc], 1e-8)
row_i <- rep(seq_len(n_cells), times = k_nn)
col_j <- as.integer(nn_idx)
d_ij <- as.numeric(nn_dist)
w_val <- exp(-(d_ij^2) / pmax(sigma[row_i] * sigma[col_j], 1e-12))

W <- Matrix::sparseMatrix(i = row_i, j = col_j, x = w_val, dims = c(n_cells, n_cells))
W <- 0.5 * (W + Matrix::t(W))
Matrix::diag(W) <- 0
W <- Matrix::drop0(W)

# Binary kNN graph for topological reachability & PAGA cluster connectivity
A_knn <- Matrix::sparseMatrix(i = row_i, j = col_j, x = 1, dims = c(n_cells, n_cells))
A_knn <- 0.5 * (A_knn + Matrix::t(A_knn))
A_knn@x[] <- 1
Matrix::diag(A_knn) <- 0
g_knn <- igraph::graph_from_adjacency_matrix(A_knn, mode = "undirected", diag = FALSE)

deg <- Matrix::rowSums(W)
deg[deg <= 0] <- 1e-12
d_inv_sqrt <- Matrix::Diagonal(x = 1 / sqrt(deg))
T_mat <- methods::as(d_inv_sqrt %*% W %*% d_inv_sqrt, "dgCMatrix")

n_dcs_req <- max(2L, min(as.integer(n_dcs), n_cells - 2L))
n_eigs <- min(n_cells - 1L, n_dcs_req + 1L)
if (have("RSpectra") && n_cells > n_eigs + 2L) {
  eig <- RSpectra::eigs_sym(T_mat, k = n_eigs, which = "LA")
  eig_vals <- eig$values
  eig_vecs <- eig$vectors
} else {
  eig <- eigen(as.matrix(T_mat), symmetric = TRUE)
  eig_vals <- eig$values[seq_len(n_eigs)]
  eig_vecs <- eig$vectors[, seq_len(n_eigs), drop = FALSE]
}

ord_eig <- order(eig_vals, decreasing = TRUE)
eig_vals <- eig_vals[ord_eig]
eig_vecs <- eig_vecs[, ord_eig, drop = FALSE]

# Drop stationary first eigenvector (lambda ~ 1) and keep requested diffusion components
keep_idx <- seq.int(2L, min(length(eig_vals), 1L + n_dcs_req))
lam <- pmin(pmax(eig_vals[keep_idx], -0.9999), 0.9999)
psi <- eig_vecs[, keep_idx, drop = FALSE]
colnames(psi) <- paste0("DC_", seq_len(ncol(psi)))
rownames(psi) <- colnames(obj)

assay_use <- if (!is.null(assay) && nzchar(assay) && assay %in% SeuratObject::Assays(obj)) assay else Seurat::DefaultAssay(obj)
obj[["diffmap"]] <- SeuratObject::CreateDimReducObject(
  embeddings = psi,
  key = "DC_",
  assay = assay_use
)

# Root cell: medoid of root_cluster in PCA space
grp_vec <- as.character(obj[[]][[gcol]])
root_members <- which(grp_vec == root_cluster)
if (length(root_members) == 0L) stop("No cells in root_cluster: ", root_cluster, call. = FALSE)
centroid <- colMeans(X_pca[root_members, , drop = FALSE])
d_cent <- rowSums((X_pca[root_members, , drop = FALSE] - matrix(centroid, nrow = length(root_members), ncol = ncol(X_pca), byrow = TRUE))^2)
root_cell_idx <- root_members[[which.min(d_cent)]]

# Multiscale DPT coordinates M = sum (lam / (1 - lam)) * psi
scale_w <- lam / pmax(1 - lam, 1e-4)
M_mat <- sweep(psi, 2L, scale_w, "*")
root_vec <- M_mat[root_cell_idx, ]
dpt_raw <- sqrt(rowSums((M_mat - matrix(root_vec, nrow = n_cells, ncol = ncol(M_mat), byrow = TRUE))^2))

reach_dists <- igraph::distances(g_knn, v = root_cell_idx)
reachable <- is.finite(as.numeric(reach_dists[1L, ]))
n_unreachable <- as.integer(sum(!reachable))
dpt_final <- rep(NA_real_, n_cells)
if (any(reachable)) {
  fin_vals <- dpt_raw[reachable]
  max_v <- max(fin_vals)
  dpt_final[reachable] <- if (max_v > 0) fin_vals / max_v else 0
}
obj$dpt_pseudotime <- dpt_final

# PAGA cluster-level connectivity
traj_out_dir <- dirname(if (exists("trajectory_output") && !is.null(trajectory_output) && nzchar(trajectory_output)) trajectory_output else "trajectory/pseudotime_cells.tsv")
dir.create(traj_out_dir, recursive = TRUE, showWarnings = FALSE)

grp_fac <- factor(grp_vec, levels = levels_grp)
n_grp <- length(levels_grp)
grp_sizes <- as.integer(table(grp_fac))
names(grp_sizes) <- levels_grp

adj_sm <- igraph::as_adjacency_matrix(g_knn, sparse = TRUE)
paga_mat <- matrix(0, nrow = n_grp, ncol = n_grp, dimnames = list(levels_grp, levels_grp))
total_edges <- max(1, sum(adj_sm) / 2)
edge_rows <- list()

# Sparse indicator matrix G (cells x clusters) -> cluster-to-cluster edge sum C = t(G) %*% A %*% G
G_mat <- Matrix::sparseMatrix(i = seq_len(n_cells), j = as.integer(grp_fac), x = 1, dims = c(n_cells, n_grp))
C_edges <- as.matrix(Matrix::t(G_mat) %*% adj_sm %*% G_mat)
k_deg_cl <- as.numeric(rowSums(C_edges))

for (a in seq_len(n_grp)) {
  for (b in seq.int(a, n_grp)) {
    if (a == b) {
      paga_mat[a, b] <- 1
    } else {
      obs_e <- C_edges[a, b]
      exp_e <- (k_deg_cl[a] * k_deg_cl[b]) / max(1, 2 * total_edges)
      # Scaled connectivity index capped to [0, 1]
      score <- if (obs_e > 0) min(1, obs_e / max(1e-6, obs_e + exp_e)) else 0
      paga_mat[a, b] <- round(score, 4)
      paga_mat[b, a] <- round(score, 4)
      edge_rows[[length(edge_rows) + 1L]] <- data.frame(
        cluster_a = levels_grp[[a]],
        cluster_b = levels_grp[[b]],
        observed_edges = round(obs_e, 1),
        connectivity = round(score, 4),
        stringsAsFactors = FALSE
      )
    }
  }
}

paga_path <- file.path(traj_out_dir, "paga_connectivities.tsv")
paga_edges_df <- if (length(edge_rows)) do.call(rbind, edge_rows) else data.frame(
  cluster_a = character(0), cluster_b = character(0), observed_edges = numeric(0), connectivity = numeric(0)
)
paga_edges_df <- paga_edges_df[order(-paga_edges_df$connectivity), , drop = FALSE]
utils::write.table(paga_edges_df, file = paga_path, sep = "\t", quote = FALSE, row.names = FALSE)

cells_path <- if (exists("trajectory_output") && !is.null(trajectory_output) && nzchar(trajectory_output)) {
  trajectory_output
} else {
  file.path(traj_out_dir, "pseudotime_cells.tsv")
}
cells_df <- data.frame(
  cell = colnames(obj),
  cluster = grp_vec,
  dpt_pseudotime = round(dpt_final, 6),
  DC_1 = round(psi[, 1L], 6),
  DC_2 = round(if (ncol(psi) >= 2L) psi[, 2L] else rep(0, n_cells), 6),
  stringsAsFactors = FALSE
)
utils::write.table(cells_df, file = cells_path, sep = "\t", quote = FALSE, row.names = FALSE)

# Plot 1: PAGA coarse cluster graph in UMAP or DC1-DC2 coordinates
has_umap <- "umap" %in% SeuratObject::Reductions(obj)
vis_emb <- if (has_umap) Seurat::Embeddings(obj, "umap")[, 1:2, drop = FALSE] else psi[, 1:2, drop = FALSE]
node_df <- data.frame(
  cluster = levels_grp,
  x = vapply(levels_grp, function(lv) stats::median(vis_emb[grp_vec == lv, 1L]), numeric(1)),
  y = vapply(levels_grp, function(lv) stats::median(vis_emb[grp_vec == lv, 2L]), numeric(1)),
  n_cells = grp_sizes,
  is_root = levels_grp == root_cluster,
  stringsAsFactors = FALSE
)
plot_edges <- paga_edges_df[paga_edges_df$connectivity >= 0.05, , drop = FALSE]
if (nrow(plot_edges) > 0L) {
  pos_map_x <- stats::setNames(node_df$x, node_df$cluster)
  pos_map_y <- stats::setNames(node_df$y, node_df$cluster)
  plot_edges$x <- pos_map_x[plot_edges$cluster_a]
  plot_edges$y <- pos_map_y[plot_edges$cluster_a]
  plot_edges$xend <- pos_map_x[plot_edges$cluster_b]
  plot_edges$yend <- pos_map_y[plot_edges$cluster_b]
}

p_paga <- ggplot2::ggplot()
if (nrow(plot_edges) > 0L) {
  p_paga <- p_paga + ggplot2::geom_segment(
    data = plot_edges,
    ggplot2::aes(x = x, y = y, xend = xend, yend = yend, linewidth = connectivity),
    color = "#64748B", alpha = 0.75
  ) + ggplot2::scale_linewidth_continuous(range = c(0.4, 3.0))
}
p_paga <- p_paga +
  ggplot2::geom_point(
    data = node_df,
    ggplot2::aes(x = x, y = y, size = n_cells, fill = is_root),
    shape = 21, color = "#0F172A", stroke = 1.0
  ) +
  ggplot2::geom_text(
    data = node_df,
    ggplot2::aes(x = x, y = y, label = cluster),
    vjust = -1.1, size = 3.5, fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = c("FALSE" = "#38BDF8", "TRUE" = "#F97316"), guide = "none") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::labs(
    title = sprintf("PAGA cluster connectivity graph (root: %s)", root_cluster),
    x = if (has_umap) "UMAP_1" else "DC_1",
    y = if (has_umap) "UMAP_2" else "DC_2",
    size = "Cells"
  )
show_plot(p_paga, "trajectory-paga", width = 6.5, height = 5.2)

# Plot 2: Pseudotime embedding
emb_df <- data.frame(
  x = vis_emb[, 1L],
  y = vis_emb[, 2L],
  cluster = grp_vec,
  dpt_pseudotime = dpt_final,
  stringsAsFactors = FALSE
)
p_grp <- ggplot2::ggplot(emb_df, ggplot2::aes(x = x, y = y, color = cluster)) +
  ggplot2::geom_point(size = 1.2, alpha = 0.85) +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::labs(title = gcol, x = if (has_umap) "UMAP_1" else "DC_1", y = if (has_umap) "UMAP_2" else "DC_2")
p_dpt <- ggplot2::ggplot(emb_df, ggplot2::aes(x = x, y = y, color = dpt_pseudotime)) +
  ggplot2::geom_point(size = 1.2, alpha = 0.85) +
  ggplot2::scale_color_gradientn(colors = c("#440154", "#21908C", "#FDE725"), na.value = "#CBD5E1") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::labs(title = "Diffusion Pseudotime (DPT)", color = "DPT", x = if (has_umap) "UMAP_1" else "DC_1", y = "")

p_comb <- if (have("patchwork")) patchwork::wrap_plots(p_grp, p_dpt, ncol = 2L) else p_dpt
show_plot(p_comb, "trajectory-pseudotime", width = 10.0, height = 4.6)

fin_dpt <- dpt_final[is.finite(dpt_final)]
analysis_steps <- c(analysis_steps, "trajectory")
traj_info <- list(
  group_by = gcol,
  root_cluster = root_cluster,
  root_cell = colnames(obj)[[root_cell_idx]],
  n_dcs = as.integer(ncol(psi)),
  pseudotime = list(
    min = if (length(fin_dpt)) round(min(fin_dpt), 4) else NULL,
    max = if (length(fin_dpt)) round(max(fin_dpt), 4) else NULL,
    unreachable_cells = n_unreachable
  ),
  tables = chr(c(cells_path, paga_path))
)
cat(sprintf("trajectory (root=%s, %d DCs, unreachable=%d)\n", root_cluster, ncol(psi), n_unreachable))
