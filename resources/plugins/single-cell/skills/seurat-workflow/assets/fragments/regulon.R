# TF regulon activity inference (AUCell recovery AUC and weighted ULM linear model t-statistic
# on the unscaled RNA data layer). Expression-based regulon activity reflects target co-expression
# rather than physical DNA binding; pair with scATAC / ChIP-seq to confirm motif occupancy.
need("ggplot2", "Matrix")

if (!(regulon_method %in% c("aucell", "ulm"))) {
  stop("regulon_method must be 'aucell' or 'ulm', got: ", regulon_method, call. = FALSE)
}

.curated_regulons <- list(
  TP53  = c("CDKN1A", "MDM2", "BAX", "BBC3", "GADD45A", "FAS", "TNFRSF10B", "DDB2", "RRM2B", "TIGAR"),
  NFKB1 = c("NFKBIA", "TNFAIP3", "IL1B", "IL6", "CCL2", "CXCL8", "ICAM1", "BCL2A1", "TRAF1", "RELB"),
  STAT1 = c("IRF1", "GBP1", "CXCL9", "CXCL10", "ISG15", "STAT2", "TAP1", "PSMB9", "IDO1", "OAS1"),
  STAT3 = c("SOCS3", "BCL3", "MCL1", "MYC", "CCND1", "VEGFA", "BIRC5", "PIM1", "IL10", "BCL2L1"),
  MYC   = c("ODC1", "NCL", "NPM1", "CDK4", "LDHA", "CAD", "SRM", "FBL", "EIF4E", "APEX1"),
  HIF1A = c("VEGFA", "SLC2A1", "LDHA", "PDK1", "BNIP3", "CA9", "ENO1", "HK2", "PGK1", "ALDOA"),
  JUN   = c("FOS", "ATF3", "DUSP1", "EGR1", "CDKN1A", "MMP1", "IL6", "CCL2", "HB-EGF", "CCND1"),
  FOS   = c("JUN", "EGR1", "NR4A1", "DUSP1", "ATF3", "PTGS2", "IL6", "MMP1", "VEGFD", "IER2"),
  IRF7  = c("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IFI44L", "RSAD2", "IRF1", "HERC5"),
  E2F1  = c("MCM2", "MCM6", "PCNA", "TOP2A", "MKI67", "CCNE1", "CDK1", "RRM2", "TYMS", "CDC6"),
  FOXP3 = c("IL2RA", "CTLA4", "TIGIT", "TNFRSF18", "IKZF2", "CCR8", "LRRC32", "ICOS", "ENTPD1", "SELL"),
  TBX21 = c("IFNG", "GZMB", "PRF1", "CXCR3", "CCL5", "EOMES", "NKG7", "GNLY", "KLRD1", "STAT4"),
  GATA3 = c("IL4", "IL5", "IL13", "CCR4", "MAF", "IL1RL1", "PTGDR2", "KLRG1", "AREG", "BATF"),
  PAX5  = c("CD19", "MS4A1", "CD79A", "CD79B", "BLNK", "EBF1", "SPIB", "BANK1", "FCRLA", "VPREB3"),
  SPI1  = c("CSF1R", "TYROBP", "FCER1G", "CD68", "CD14", "LYZ", "AIF1", "ITGAM", "CLEC7A", "CTSS"),
  CEBPB = c("IL6", "CCL3", "PTGS2", "S100A8", "S100A9", "SOD2", "NAMPT", "CD14", "FCGR3A", "CXCL2"),
  SOX9  = c("COL2A1", "ACAN", "COMP", "FOXA2", "KRT19", "SOX4", "SFRP5", "FGFBP1", "SPP1", "CLU"),
  KLF4  = c("CDKN1A", "CDH1", "EPCAM", "KRT8", "KRT18", "IVL", "SPRR1A", "CEACAM1", "MUC1", "ZBTB7B")
)

.load_regulons_r <- function(path) {
  if (is.null(path) || !nzchar(path)) {
    out <- lapply(.curated_regulons, function(genes) stats::setNames(rep(1.0, length(genes)), genes))
    return(list(resource = "curated_tf_starter_v1", regulons = out))
  }
  if (!file.exists(path)) stop("regulons_path not found: ", path, call. = FALSE)
  low <- tolower(path)
  out <- list()
  if (grepl("[.]gmt$", low)) {
    for (ln in readLines(path, warn = FALSE)) {
      parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
      if (length(parts) >= 3L && nzchar(trimws(parts[[1]]))) {
        gs <- unique(trimws(parts[3:length(parts)]))
        gs <- gs[nzchar(gs)]
        if (length(gs)) out[[trimws(parts[[1]])]] <- stats::setNames(rep(1.0, length(gs)), gs)
      }
    }
  } else {
    sep <- if (grepl("[.]csv$", low)) "," else "\t"
    df <- utils::read.delim(path, sep = sep, stringsAsFactors = FALSE)
    lcols <- stats::setNames(colnames(df), tolower(trimws(colnames(df))))
    tf_col <- lcols[["source"]] %||% lcols[["tf"]] %||% lcols[["regulon"]]
    tgt_col <- lcols[["target"]] %||% lcols[["gene"]]
    wt_col <- lcols[["weight"]] %||% lcols[["mor"]]
    if (is.null(tf_col) || is.null(tgt_col)) {
      stop("regulons_path table requires source/tf and target/gene columns", call. = FALSE)
    }
    tfs <- trimws(as.character(df[[tf_col]]))
    tgts <- trimws(as.character(df[[tgt_col]]))
    wts <- if (!is.null(wt_col)) suppressWarnings(as.numeric(df[[wt_col]])) else rep(1.0, nrow(df))
    wts[!is.finite(wts)] <- 1.0
    for (tf in unique(tfs[nzchar(tfs)])) {
      idx <- which(tfs == tf & nzchar(tgts))
      if (length(idx)) {
        vec <- wts[idx]
        names(vec) <- tgts[idx]
        # Keep last weight per unique target
        vec <- vec[!duplicated(names(vec), fromLast = TRUE)]
        out[[tf]] <- vec
      }
    }
  }
  list(resource = basename(path), regulons = out)
}

assay_use <- if (!is.null(assay) && nzchar(assay) && assay %in% SeuratObject::Assays(obj)) assay else Seurat::DefaultAssay(obj)
Seurat::DefaultAssay(obj) <- assay_use
obj[[assay_use]] <- tryCatch(SeuratObject::JoinLayers(obj[[assay_use]]), error = function(e) obj[[assay_use]])

expr_mat <- tryCatch(
  SeuratObject::LayerData(obj, assay = assay_use, layer = "data"),
  error = function(e) Seurat::GetAssayData(obj, assay = assay_use, slot = "data")
)
expr_dense <- t(as.matrix(expr_mat)) # cells x genes
n_cells <- nrow(expr_dense)
n_genes <- ncol(expr_dense)

parsed_reg <- .load_regulons_r(regulons_path)
var_lookup <- stats::setNames(seq_len(n_genes), toupper(colnames(expr_dense)))

active_tfs <- character(0)
target_idx_list <- list()
weight_cols <- list()
skipped_tfs <- character(0)

for (tf in sort(names(parsed_reg$regulons))) {
  pairs <- parsed_reg$regulons[[tf]]
  idx <- unname(var_lookup[toupper(names(pairs))])
  keep <- !is.na(idx)
  if (sum(keep) >= as.integer(regulon_min_targets)) {
    uidx <- idx[keep]
    uwts <- as.numeric(pairs[keep])
    dedup <- !duplicated(uidx)
    uidx <- uidx[dedup]
    uwts <- uwts[dedup]
    active_tfs <- c(active_tfs, tf)
    target_idx_list[[tf]] <- uidx
    wvec <- numeric(n_genes)
    wvec[uidx] <- uwts
    weight_cols[[tf]] <- wvec
  } else {
    skipped_tfs <- c(skipped_tfs, tf)
  }
}

if (length(active_tfs) == 0L) {
  stop(sprintf("No TF regulon matched >= %d expressed genes", as.integer(regulon_min_targets)), call. = FALSE)
}

scores_mat <- matrix(0, nrow = n_cells, ncol = length(active_tfs), dimnames = list(rownames(expr_dense), active_tfs))

if (regulon_method == "aucell") {
  n_top <- max(5L, min(n_genes, as.integer(ceiling(as.numeric(regulon_top_frac) * n_genes))))
  for (i in seq_len(n_cells)) {
    # 0-based descending rank
    rk <- rank(-expr_dense[i, ], ties.method = "first") - 1L
    for (j in seq_along(active_tfs)) {
      t_idx <- target_idx_list[[j]]
      k <- length(t_idx)
      k_cap <- min(k, n_top)
      max_auc <- k_cap * (2 * n_top - k_cap + 1) / 2.0
      if (max_auc > 0) {
        r_sub <- rk[t_idx]
        scores_mat[i, j] <- sum(pmax(0, n_top - r_sub)) / max_auc
      }
    }
  }
} else {
  if (n_genes < 3L) stop("need >= 3 genes for ULM regulon regression", call. = FALSE)
  W <- do.call(cbind, weight_cols)
  W_c <- sweep(W, 2L, colMeans(W), "-")
  denom_w <- colSums(W_c^2)
  Y_c <- sweep(expr_dense, 1L, rowMeans(expr_dense), "-")
  denom_y <- rowSums(Y_c^2)
  cov_mat <- Y_c %*% W_c
  df_ulm <- max(1L, n_genes - 2L)
  for (j in seq_along(active_tfs)) {
    dw <- denom_w[[j]]
    if (dw <= 1e-12) next
    r2_num <- cov_mat[, j]^2
    rss <- pmax(1e-12, denom_y * dw - r2_num)
    scores_mat[, j] <- cov_mat[, j] * sqrt(df_ulm / rss)
  }
}

# Attach Regulon assay alongside RNA assay
reg_assay_obj <- tryCatch(
  SeuratObject::CreateAssay5Object(data = t(scores_mat)),
  error = function(e) SeuratObject::CreateAssayObject(data = t(scores_mat))
)
obj[["Regulon"]] <- reg_assay_obj

reg_dir <- dirname(regulon_output)
dir.create(reg_dir, recursive = TRUE, showWarnings = FALSE)
cell_df_out <- cbind(data.frame(cell = rownames(scores_mat), stringsAsFactors = FALSE), round(as.data.frame(scores_mat), 5))
utils::write.table(cell_df_out, file = regulon_output, sep = "\t", quote = FALSE, row.names = FALSE)

gcol <- if (!is.null(group_by) && nzchar(group_by) && group_by %in% colnames(obj[[]])) group_by else NULL
cluster_path <- NULL
diff_path <- NULL

if (!is.null(gcol)) {
  gvals <- as.character(obj[[]][[gcol]])
  glevels <- sorted_levels(gvals)
  cl_rows <- list()
  diff_rows <- list()
  raw_p <- numeric(0)
  for (lv in glevels) {
    in_m <- gvals == lv
    out_m <- !in_m
    cl_means <- colMeans(scores_mat[in_m, , drop = FALSE])
    cl_rows[[lv]] <- data.frame(group = lv, t(round(cl_means, 5)), check.names = FALSE, stringsAsFactors = FALSE)
    for (tf in active_tfs) {
      v_in <- scores_mat[in_m, tf]
      v_out <- scores_mat[out_m, tf]
      pv <- if (length(v_in) >= 2L && length(v_out) >= 2L) stats::wilcox.test(v_in, v_out)$p.value else 1.0
      raw_p <- c(raw_p, pv)
      diff_rows[[length(diff_rows) + 1L]] <- data.frame(
        group = lv,
        tf = tf,
        mean_activity = round(mean(v_in), 5),
        diff_vs_rest = round(mean(v_in) - (if (any(out_m)) mean(v_out) else mean(v_in)), 5),
        pvalue = pv,
        stringsAsFactors = FALSE
      )
    }
  }
  cl_df <- do.call(rbind, cl_rows)
  cluster_path <- file.path(reg_dir, "regulon_cluster_activity.tsv")
  utils::write.table(cl_df, file = cluster_path, sep = "\t", quote = FALSE, row.names = FALSE)

  diff_df <- do.call(rbind, diff_rows)
  diff_df$fdr <- stats::p.adjust(raw_p, method = "BH")
  diff_df <- diff_df[order(diff_df$fdr, -diff_df$diff_vs_rest), , drop = FALSE]
  diff_path <- file.path(reg_dir, "regulon_differential_activity.tsv")
  utils::write.table(diff_df, file = diff_path, sep = "\t", quote = FALSE, row.names = FALSE)

  top_tfs <- unique(diff_df$tf[seq_len(min(nrow(diff_df), 25L))])
  hm_df <- diff_df[diff_df$tf %in% top_tfs, , drop = FALSE]
  p_hm <- ggplot2::ggplot(hm_df, ggplot2::aes(x = group, y = tf, fill = mean_activity)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = stats::median(hm_df$mean_activity)) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)) +
    ggplot2::labs(x = gcol, y = NULL, fill = toupper(regulon_method), title = sprintf("TF regulon activity (%s)", toupper(regulon_method)))
  show_plot(p_hm, "regulon-heatmap", width = max(5.5, 0.75 * length(glevels) + 2.5), height = max(4.2, 0.32 * length(top_tfs) + 1.8))
}

analysis_steps <- c(analysis_steps, "regulon")
reg_info <- list(
  method = regulon_method,
  resource = parsed_reg$resource,
  n_tfs_scored = length(active_tfs),
  n_tfs_skipped = length(skipped_tfs),
  tfs_scored = chr(active_tfs),
  group_by = gcol,
  tables = chr(c(regulon_output, cluster_path, diff_path)[!vapply(c(regulon_output, cluster_path, diff_path), is.null, logical(1))])
)
cat(sprintf("regulon (%s: scored %d TFs across %d cells)\n", regulon_method, length(active_tfs), n_cells))
