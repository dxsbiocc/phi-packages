#!/usr/bin/env Rscript
# mo_subtype.R — Wang et al. (2014) Similarity Network Fusion (SNFtool) multi-omics subtyping
# with eigengap/silhouette K selection, per-modality NMI, external ARI/NMI, and optional KM survival.

suppressPackageStartupMessages({
  library(SNFtool)
  library(cluster)
  library(aricode)
  library(ggplot2)
  library(pheatmap)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--matrices", dest = "matrices", type = "character", default = NULL,
       help = "Comma-separated named matrices: name=path,name2=path2"),
  list(flag = "--transforms", dest = "transforms", type = "character", default = NULL,
       help = "Optional comma-separated per-modality transforms (none|log2p1|clr|zscore), e.g. rna=zscore,microbiome=clr"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional external clinical/subtype column for ARI/NMI/chi-square validation"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = NULL,
       help = "Optional survival time column in metadata for Kaplan-Meier subtype validation"),
  list(flag = "--event_col", dest = "event_col", type = "character", default = NULL,
       help = "Optional survival event column (0/1) in metadata for Kaplan-Meier validation"),
  list(flag = "--k_clusters", dest = "k_clusters", type = "integer", default = NA_integer_,
       help = "Number of subtypes K (omit to auto-select via SNFtool eigengap + silhouette over K=2..6)"),
  list(flag = "--n_neighbors", dest = "n_neighbors", type = "integer", default = 15L,
       help = "K-NN neighborhood size for SNF affinityMatrix (auto-clamped for small N)"),
  list(flag = "--sigma", dest = "sigma", type = "double", default = 0.5,
       help = "SNF affinity variance hyperparameter alpha/sigma (default 0.5)"),
  list(flag = "--n_iters", dest = "n_iters", type = "integer", default = 20L,
       help = "Number of SNF diffusion iterations (default 20)"),
  list(flag = "--max_features", dest = "max_features", type = "integer", default = 2000L,
       help = "Top variable features per modality (default 2000)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/snf",
       help = "Output directory")
), description = "Similarity Network Fusion (SNFtool) multi-omics subtyping with clinical & survival validation.")

if (is.null(opts$matrices) || !nzchar(opts$matrices)) fail("--matrices is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat_paths <- parse_named_matrices(opts$matrices)
mats_raw <- lapply(mat_paths, read_matrix_table)
mod_names <- names(mats_raw)

# Parse optional per-modality transforms
tx_map <- setNames(rep("zscore", length(mod_names)), mod_names)
if (!is.null(opts$transforms) && nzchar(opts$transforms)) {
  for (it in split_csv_arg(opts$transforms)) {
    pos <- regexpr("=", it, fixed = TRUE)[[1L]]
    if (pos >= 2L) {
      nm <- trimws(substr(it, 1L, pos - 1L))
      val <- trimws(substr(it, pos + 1L, nchar(it)))
      if (nm %in% mod_names) tx_map[[nm]] <- val
    }
  }
}

shared_s <- Reduce(intersect, lapply(mats_raw, colnames))
meta <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- load_metadata(opts$metadata, opts$sample_col)
  shared_s <- intersect(shared_s, rownames(meta))
}
n_samp <- length(shared_s)
if (n_samp < 6L) fail(paste0("SNF subtyping requires >=6 shared samples (found ", n_samp, ")."))
if (n_samp > 1500L) fail(paste0("SNF computes O(N^2) affinity matrices; N=", n_samp, " exceeds local-host safety limit (1500). Subsample or cluster on MOFA2 factors from local/modules/mofa2-train."))

K_nn <- max(3L, min(as.integer(opts$n_neighbors), floor(n_samp / 2L), n_samp - 2L))

# Compute per-modality affinity matrices
aff_list <- list()
for (nm in mod_names) {
  m <- mats_raw[[nm]][, shared_s, drop = FALSE]
  m <- impute_row_median(m)
  m <- top_var_features(m, opts$max_features)
  if (tx_map[[nm]] == "clr") {
    m <- transform_matrix(m, "clr")
    m <- transform_matrix(m, "zscore")
  } else {
    m <- transform_matrix(m, tx_map[[nm]])
  }
  # Samples x features for SNFtool::dist2
  x_sf <- t(m)
  dmat <- SNFtool::dist2(x_sf, x_sf)
  aff_list[[nm]] <- SNFtool::affinityMatrix(dmat, K = K_nn, sigma = opts$sigma)
}

W <- SNFtool::SNF(aff_list, K = K_nn, t = as.integer(opts$n_iters))
rownames(W) <- shared_s
colnames(W) <- shared_s

# Determine optimal K
max_k <- min(6L, n_samp - 2L)
cand_ks <- seq(2L, max(2L, max_k))
eig_est <- tryCatch(SNFtool::estimateNumberOfClustersGivenGraph(W, NUMC = cand_ks), error = function(e) NULL)

# Distance matrix derived from fused similarity for silhouette & MDS embedding
W_norm <- W / max(W)
diag(W_norm) <- 1
D_mat <- 1 - W_norm
D_mat[D_mat < 0] <- 0
D_fused <- as.dist(D_mat)

sil_scores <- vapply(cand_ks, function(k) {
  cl <- SNFtool::spectralClustering(W, K = k)
  if (length(unique(cl)) < 2L) return(-1)
  mean(cluster::silhouette(cl, D_fused)[, 3L])
}, numeric(1L))
names(sil_scores) <- paste0("K=", cand_ks)

if (!is.na(opts$k_clusters) && opts$k_clusters >= 2L && opts$k_clusters < n_samp) {
  k_opt <- as.integer(opts$k_clusters)
} else {
  # Combine eigengap preference with best silhouette
  best_sil_k <- cand_ks[[which.max(sil_scores)]]
  if (!is.null(eig_est) && length(eig_est) >= 1L && eig_est[[1L]] %in% cand_ks) {
    eig_k <- as.integer(eig_est[[1L]])
    k_opt <- if (sil_scores[[paste0("K=", eig_k)]] >= max(sil_scores) - 0.05) eig_k else best_sil_k
  } else {
    k_opt <- best_sil_k
  }
}

clusters <- SNFtool::spectralClustering(W, K = k_opt)
sil_opt <- mean(cluster::silhouette(clusters, D_fused)[, 3L])

# Per-modality NMI concordance
mod_nmi <- lapply(mod_names, function(nm) {
  cl_m <- SNFtool::spectralClustering(aff_list[[nm]], K = k_opt)
  list(modality = nm, modality_concordance_nmi = round(aricode::NMI(clusters, cl_m), 4))
})
names(mod_nmi) <- mod_names

# External clinical group validation
group_assoc <- NULL
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  ext_lbl <- as.character(meta[shared_s, opts$group_col])
  ok <- !is.na(ext_lbl) & nzchar(ext_lbl)
  if (sum(ok) >= 6L && length(unique(ext_lbl[ok])) >= 2L) {
    tbl <- table(subtype = clusters[ok], external = ext_lbl[ok])
    chi_p <- tryCatch(chisq.test(tbl, simulate.p.value = TRUE, B = 2000L)$p.value, error = function(e) NA_real_)
    group_assoc <- list(
      group_col = opts$group_col,
      ari = round(aricode::ARI(clusters[ok], ext_lbl[ok]), 4),
      nmi = round(aricode::NMI(clusters[ok], ext_lbl[ok]), 4),
      chisq_pvalue = signif(chi_p, 4)
    )
  }
}

# Save cluster assignments & fused similarity matrix
assign_df <- data.frame(
  sample = shared_s,
  subtype = paste0("Subtype_", clusters),
  cluster_id = as.integer(clusters),
  stringsAsFactors = FALSE
)
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  assign_df[[opts$group_col]] <- meta[shared_s, opts$group_col]
}
assign_tsv <- file.path(opts$output_dir, "snf_cluster_assignments.tsv")
data.table::fwrite(assign_df, assign_tsv, sep = "\t")

sim_df <- cbind(data.frame(sample = shared_s, stringsAsFactors = FALSE), as.data.frame(W))
sim_tsv <- file.path(opts$output_dir, "snf_fused_similarity.tsv")
data.table::fwrite(sim_df, sim_tsv, sep = "\t")

artifacts <- list(
  cluster_assignments_tsv = write_artifact(
    assign_tsv, tool = "mo_subtype.R", title = "SNF Multi-Omics Subtype Assignments",
    inputs = unname(unlist(mat_paths))
  ),
  fused_similarity_tsv = write_artifact(
    sim_tsv, tool = "mo_subtype.R", title = "SNF Fused Sample Similarity Matrix",
    inputs = unname(unlist(mat_paths))
  )
)

# Spectral / MDS 2D embedding plot
mds <- cmdscale(D_fused, k = 2L)
emb_df <- data.frame(
  sample = shared_s,
  Dim1 = mds[, 1L],
  Dim2 = mds[, 2L],
  Subtype = factor(paste0("Subtype_", clusters)),
  stringsAsFactors = FALSE
)
p_emb <- ggplot(emb_df, aes(x = Dim1, y = Dim2, color = Subtype)) +
  geom_point(size = 2.8, alpha = 0.9) +
  stat_ellipse(level = 0.68, linewidth = 0.6, linetype = "dashed") +
  scale_color_manual(values = PHI_PALETTE[seq_len(k_opt)]) +
  labs(
    title = sprintf("SNF Multi-Omics Subtypes (K = %d)", k_opt),
    subtitle = sprintf("Mean Silhouette = %.3f | K-NN = %d | %d Modalities", sil_opt, K_nn, length(mod_names)),
    x = "Fused Similarity MDS 1", y = "Fused Similarity MDS 2"
  ) +
  theme_phi()

# Modality NMI barplot
nmi_df <- data.frame(
  modality = mod_names,
  nmi = vapply(mod_nmi, function(x) x$modality_concordance_nmi, numeric(1L)),
  stringsAsFactors = FALSE
)
p_nmi <- ggplot(nmi_df, aes(x = reorder(modality, nmi), y = nmi)) +
  geom_col(fill = "#1B4F72", width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", nmi)), hjust = -0.15, size = 3.5, fontface = "bold") +
  coord_flip() +
  ylim(0, 1.12) +
  labs(title = "Per-Modality Concordance (NMI)", x = NULL, y = "NMI with Fused Subtypes") +
  theme_phi()

p_comb <- p_emb + p_nmi + plot_layout(widths = c(1.6, 1))
emb_png <- file.path(opts$output_dir, "snf_embedding_and_nmi.png")
save_png(p_comb, emb_png, width = 11, height = 5)
artifacts$embedding_png <- write_artifact(
  emb_png, tool = "mo_subtype.R", title = "SNF Subtype Embedding & Modality NMI",
  inputs = unname(unlist(mat_paths))
)

# Cluster-ordered fused similarity heatmap
ord <- order(clusters)
W_ord <- W[ord, ord]
diag(W_ord) <- NA
ann_col <- data.frame(Subtype = factor(paste0("Subtype_", clusters[ord])))
rownames(ann_col) <- shared_s[ord]
hm_png <- file.path(opts$output_dir, "snf_fused_similarity_heatmap.png")
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(hm_png, width = 7.5, height = 6.8, units = "in", res = 300)
} else {
  png(hm_png, width = 7.5, height = 6.8, units = "in", res = 300)
}
pheatmap::pheatmap(
  W_ord,
  cluster_rows = FALSE, cluster_cols = FALSE,
  show_rownames = n_samp <= 40L, show_colnames = FALSE,
  annotation_col = ann_col,
  main = sprintf("SNF Fused Sample Similarity Matrix (K = %d)", k_opt)
)
dev.off()
artifacts$heatmap_png <- write_artifact(
  hm_png, tool = "mo_subtype.R", title = "SNF Fused Similarity Heatmap",
  inputs = unname(unlist(mat_paths))
)

# Optional Kaplan-Meier survival validation
surv_summary <- NULL
if (!is.null(meta) && !is.null(opts$time_col) && !is.null(opts$event_col) &&
    opts$time_col %in% colnames(meta) && opts$event_col %in% colnames(meta)) {
  require_pkg("survival")
  sdf <- data.frame(
    time = suppressWarnings(as.numeric(meta[shared_s, opts$time_col])),
    event = suppressWarnings(as.numeric(meta[shared_s, opts$event_col])),
    subtype = factor(paste0("Subtype_", clusters)),
    stringsAsFactors = FALSE
  )
  sdf <- sdf[is.finite(sdf$time) & is.finite(sdf$event), , drop = FALSE]
  if (nrow(sdf) >= 10L && length(unique(sdf$subtype)) >= 2L) {
    fit <- survival::survfit(survival::Surv(time, event) ~ subtype, data = sdf)
    diff_res <- survival::survdiff(survival::Surv(time, event) ~ subtype, data = sdf)
    logrank_p <- 1 - pchisq(diff_res$chisq, df = length(diff_res$n) - 1L)
    surv_summary <- list(
      n_samples = nrow(sdf),
      n_events = sum(sdf$event == 1),
      logrank_chisq = round(diff_res$chisq, 4),
      logrank_pvalue = signif(logrank_p, 4)
    )
    if (requireNamespace("survminer", quietly = TRUE)) {
      km_plot <- survminer::ggsurvplot(
        fit, data = sdf, pval = TRUE, risk.table = TRUE,
        palette = PHI_PALETTE[seq_len(k_opt)],
        ggtheme = theme_phi(),
        title = sprintf("Survival Stratification by SNF Multi-Omics Subtypes (K = %d)", k_opt)
      )
      km_png <- file.path(opts$output_dir, "snf_subtype_km_survival.png")
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(km_png, width = 8, height = 6.5, units = "in", res = 300)
      } else {
        png(km_png, width = 8, height = 6.5, units = "in", res = 300)
      }
      print(km_plot)
      dev.off()
      artifacts$km_survival_png <- write_artifact(
        km_png, tool = "mo_subtype.R", title = "SNF Subtype Kaplan-Meier Survival Plot",
        inputs = c(unname(unlist(mat_paths)), opts$metadata)
      )
    }
  }
}

emit(list(
  tool = "mo_subtype.R",
  n_shared_samples = n_samp,
  n_modalities = length(mod_names),
  n_neighbors_used = K_nn,
  k_clusters = k_opt,
  silhouette_score = round(sil_opt, 4),
  silhouette_by_k = as.list(round(sil_scores, 4)),
  modalities = mod_nmi,
  group_association = group_assoc,
  survival_validation = surv_summary,
  artifacts = artifacts
))
