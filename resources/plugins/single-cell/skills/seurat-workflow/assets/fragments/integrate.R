# Multi-sample batch integration via Seurat v5/v6 native IntegrateLayers
# (RPCAIntegration, CCAIntegration, or JointPCAIntegration) without external Harmony.
if (!batch_column %in% colnames(obj[[]])) {
  message("No '", batch_column, "' column in metadata; skipping Seurat integration.")
  analysis_notes <- c(analysis_notes, paste0("integration skipped: missing batch column ", batch_column))
  integration_info <- list(skipped = paste0("missing batch column: ", batch_column), batch_column = batch_column)
} else {
  assay_name <- if (!is.null(assay) && nzchar(assay) && assay %in% SeuratObject::Assays(obj)) assay else Seurat::DefaultAssay(obj)
  batches <- as.character(obj[[]][[batch_column]])
  batch_tab <- table(batches[!is.na(batches) & nzchar(batches)])
  if (length(batch_tab) < 2L) {
    message("Fewer than 2 batches in '", batch_column, "'; skipping Seurat integration.")
    analysis_notes <- c(analysis_notes, "integration skipped: fewer than 2 batches")
    integration_info <- list(skipped = "fewer than 2 batches", batch_column = batch_column, n_batches = length(batch_tab))
  } else {
    method_key <- tolower(integrate_method)
    method_fn <- switch(
      method_key,
      rpca = Seurat::RPCAIntegration,
      cca = Seurat::CCAIntegration,
      jpca = Seurat::JointPCAIntegration,
      stop("integrate_method must be 'rpca', 'cca', or 'jpca', got: ", integrate_method, call. = FALSE)
    )

    Seurat::DefaultAssay(obj) <- assay_name
    cnt_layers <- SeuratObject::Layers(obj[[assay_name]], search = "^counts")
    if (length(cnt_layers) <= 1L) {
      obj[[assay_name]] <- split(obj[[assay_name]], f = batches)
    }

    min_batch_cells <- min(as.integer(batch_tab))
    safe_npcs <- max(2L, min(as.integer(n_pcs), min_batch_cells - 1L, nrow(obj) - 1L))
    safe_dims <- seq_len(max(2L, min(as.integer(dims), safe_npcs)))
    k_wt <- max(5L, min(100L, min_batch_cells - 1L))

    obj <- Seurat::NormalizeData(obj, scale.factor = scale_factor, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, selection.method = selection_method, nfeatures = min(as.integer(n_hvg), nrow(obj)), verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    obj <- Seurat::RunPCA(obj, npcs = safe_npcs, seed.use = seed, verbose = FALSE)

    if (min_batch_cells >= 5L) {
      umap_k <- max(3L, min(30L, ncol(obj) - 1L))
      obj <- Seurat::RunUMAP(obj, reduction = "pca", dims = safe_dims, n.neighbors = umap_k,
                             reduction.name = "umap.unintegrated", seed.use = seed, verbose = FALSE)
    }

    new_red <- paste0("integrated.", method_key)
    obj <- Seurat::IntegrateLayers(
      object = obj,
      method = method_fn,
      orig.reduction = "pca",
      new.reduction = new_red,
      dims = safe_dims,
      k.weight = k_wt,
      verbose = FALSE
    )
    obj[[assay_name]] <- tryCatch(SeuratObject::JoinLayers(obj[[assay_name]]), error = function(e) obj[[assay_name]])

    use_dims <- seq_len(min(length(safe_dims), ncol(SeuratObject::Embeddings(obj, new_red))))
    obj <- Seurat::FindNeighbors(obj, reduction = new_red, dims = use_dims, k.param = max(3L, min(20L, ncol(obj) - 1L)), verbose = FALSE)
    res_vec <- as.numeric(resolution)
    obj <- Seurat::FindClusters(obj, resolution = res_vec, algorithm = cluster_algorithm, random.seed = seed, verbose = FALSE)
    umap_k <- max(3L, min(30L, ncol(obj) - 1L))
    obj <- Seurat::RunUMAP(obj, reduction = new_red, dims = use_dims, n.neighbors = umap_k,
                           reduction.name = "umap", seed.use = seed, verbose = FALSE)

    cluster_columns <<- paste0(assay_name, "_snn_res.", res_vec)

    # Batch mixing metric: normalized Shannon entropy of k-NN batch labels
    .batch_entropy <- function(emb, batch_labels, k = 15L) {
      n <- nrow(emb)
      k_eff <- max(2L, min(as.integer(k), n - 1L))
      lvls <- unique(batch_labels)
      if (length(lvls) < 2L || n < 5L) return(NA_real_)
      dmat <- as.matrix(stats::dist(emb[, seq_len(min(10L, ncol(emb))), drop = FALSE]))
      max_ent <- log(length(lvls))
      ents <- vapply(seq_len(n), function(i) {
        nbrs <- order(dmat[i, ])[2:(k_eff + 1L)]
        p <- table(batch_labels[nbrs]) / k_eff
        -sum(p * log(p)) / max_ent
      }, numeric(1))
      round(mean(ents), 4)
    }

    ent_before <- .batch_entropy(SeuratObject::Embeddings(obj, "pca"), batches)
    ent_after <- .batch_entropy(SeuratObject::Embeddings(obj, new_red), batches)

    if (have("ggplot2") && "umap.unintegrated" %in% names(obj@reductions)) {
      p_before <- Seurat::DimPlot(obj, reduction = "umap.unintegrated", group.by = batch_column) +
        ggplot2::ggtitle(paste0("Before (", batch_column, ")"))
      p_after <- Seurat::DimPlot(obj, reduction = "umap", group.by = batch_column) +
        ggplot2::ggtitle(paste0("After ", toupper(method_key)))
      combined <- if (have("patchwork")) patchwork::wrap_plots(p_before, p_after, ncol = 2) else p_after
      show_plot(combined, "integrate-before-after", width = 12, height = 5)
    }

    analysis_steps <- c(analysis_steps, "integrate")
    integration_info <- list(
      method = method_key,
      batch_column = batch_column,
      n_batches = length(batch_tab),
      batches = as.list(as.integer(batch_tab)),
      new_reduction = new_red,
      dims_used = max(use_dims),
      k_weight = k_wt,
      batch_entropy_before = ent_before,
      batch_entropy_after = ent_after
    )
    names(integration_info$batches) <- names(batch_tab)
    cat(sprintf("integrated %d batches with Seurat %s (entropy %.3f -> %.3f)\n",
                length(batch_tab), toupper(method_key), ent_before, ent_after))
  }
}
