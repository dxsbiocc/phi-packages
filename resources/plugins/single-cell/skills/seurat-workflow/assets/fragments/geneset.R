# Functional gene set module scoring (Seurat::AddModuleScore) and per-cluster summary.
need("ggplot2")

.load_genesets_r <- function(path) {
  if (is.null(path) || !nzchar(path)) {
    return(list(
      resource = "curated_starter_v1",
      sets = list(
        Interferon_Response = c("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "GBP1", "CXCL10"),
        Inflammatory_NFkB = c("NFKBIA", "TNFAIP3", "IL1B", "IL6", "CCL2", "CXCL8", "ICAM1", "TNF"),
        Cell_Cycle_S_G2M = c("MKI67", "TOP2A", "PCNA", "MCM2", "MCM6", "CDK1", "CCNB1", "TYMS"),
        Cytotoxicity_NK_CD8 = c("GZMB", "PRF1", "IFNG", "NKG7", "GNLY", "KLRD1", "CCL5", "CTSW"),
        T_Reg_Suppression = c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "TNFRSF18", "CCR8"),
        Myeloid_Activation = c("LYZ", "CD68", "CD14", "TYROBP", "FCER1G", "CSF1R", "AIF1", "S100A8"),
        Hypoxia_Glycolysis = c("VEGFA", "SLC2A1", "LDHA", "PDK1", "BNIP3", "ENO1", "HK2", "PGK1"),
        P53_Stress_Arrest = c("TP53", "CDKN1A", "MDM2", "BAX", "GADD45A", "FAS", "BBC3")
      )
    ))
  }
  if (!file.exists(path)) stop("genesets_path not found: ", path, call. = FALSE)
  low <- tolower(path)
  sets <- list()
  if (grepl("[.]json$", low)) {
    raw <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    for (nm in names(raw)) sets[[nm]] <- unique(trimws(as.character(unlist(raw[[nm]]))))
  } else if (grepl("[.]gmt$", low)) {
    for (ln in readLines(path, warn = FALSE)) {
      parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
      if (length(parts) >= 3L && nzchar(trimws(parts[[1]]))) {
        sets[[trimws(parts[[1]])]] <- unique(trimws(parts[3:length(parts)]))
      }
    }
  } else {
    sep <- if (grepl("[.]csv$", low)) "," else "\t"
    df <- utils::read.delim(path, sep = sep, header = FALSE, stringsAsFactors = FALSE)
    if (ncol(df) < 2L) stop("gene set TSV needs >=2 columns", call. = FALSE)
    if (tolower(trimws(df[1, 1])) %in% c("geneset", "gene_set", "pathway", "term", "set")) df <- df[-1, , drop = FALSE]
    for (nm in unique(trimws(df[[1]]))) {
      sets[[nm]] <- unique(trimws(df[[2]][trimws(df[[1]]) == nm]))
    }
  }
  list(resource = basename(path), sets = sets)
}

assay_name <- if (!is.null(assay) && nzchar(assay) && assay %in% SeuratObject::Assays(obj)) assay else Seurat::DefaultAssay(obj)
Seurat::DefaultAssay(obj) <- assay_name
obj[[assay_name]] <- tryCatch(SeuratObject::JoinLayers(obj[[assay_name]]), error = function(e) obj[[assay_name]])

parsed <- .load_genesets_r(genesets_path)
feat_names <- rownames(obj)
feat_lookup <- stats::setNames(feat_names, toupper(feat_names))

matched_sets <- list()
skipped_sets <- character(0)
for (nm in names(parsed$sets)) {
  hits <- unname(feat_lookup[toupper(parsed$sets[[nm]])])
  hits <- unique(hits[!is.na(hits)])
  if (length(hits) >= 2L) matched_sets[[nm]] <- hits else skipped_sets <- c(skipped_sets, nm)
}
if (length(matched_sets) == 0L) stop("0 gene sets had >=2 matched features", call. = FALSE)

safe_nbin <- max(2L, min(as.integer(geneset_n_bins), max(2L, length(feat_names) %/% 5L)))
safe_ctrl <- max(5L, min(as.integer(geneset_ctrl_size), max(5L, length(feat_names) %/% 4L)))
set.seed(seed)
obj <- Seurat::AddModuleScore(
  obj,
  features = unname(matched_sets),
  nbin = safe_nbin,
  ctrl = safe_ctrl,
  name = "PhiGS_",
  seed = seed
)

raw_cols <- paste0("PhiGS_", seq_along(matched_sets))
clean_cols <- paste0("score_", names(matched_sets))
for (i in seq_along(matched_sets)) {
  obj[[clean_cols[[i]]]] <- obj[[raw_cols[[i]], drop = TRUE]]
  obj[[raw_cols[[i]]]] <- NULL
}

gs_dir <- dirname(geneset_output)
dir.create(gs_dir, recursive = TRUE, showWarnings = FALSE)
cell_df <- obj[[]][, clean_cols, drop = FALSE]
colnames(cell_df) <- names(matched_sets)
cell_df_out <- cbind(data.frame(cell = rownames(cell_df), stringsAsFactors = FALSE), round(cell_df, 5))
cell_path <- file.path(gs_dir, "cell_geneset_scores.tsv")
utils::write.table(cell_df_out, file = cell_path, sep = "\t", quote = FALSE, row.names = FALSE)

gcol <- if (!is.null(group_by) && group_by %in% colnames(obj[[]])) group_by else NULL
sum_path <- geneset_output
if (!is.null(gcol)) {
  gvals <- as.character(obj[[]][[gcol]])
  glevels <- sorted_levels(gvals)
  sum_rows <- list()
  raw_p <- numeric(0)
  for (lv in glevels) {
    in_m <- gvals == lv
    out_m <- !in_m
    for (gname in names(matched_sets)) {
      v_in <- cell_df[in_m, gname]
      v_out <- cell_df[out_m, gname]
      pv <- if (length(v_in) >= 2L && length(v_out) >= 2L) stats::wilcox.test(v_in, v_out)$p.value else 1.0
      raw_p <- c(raw_p, pv)
      sum_rows[[length(sum_rows) + 1L]] <- data.frame(
        group = lv,
        geneset = gname,
        n_cells = as.integer(sum(in_m)),
        n_genes_matched = length(matched_sets[[gname]]),
        mean_score = round(mean(v_in), 5),
        diff_vs_rest = round(mean(v_in) - (if (any(out_m)) mean(v_out) else mean(v_in)), 5),
        pvalue = pv,
        stringsAsFactors = FALSE
      )
    }
  }
  sum_df <- do.call(rbind, sum_rows)
  sum_df$fdr <- stats::p.adjust(raw_p, method = "BH")
  sum_df <- sum_df[order(sum_df$fdr, -sum_df$diff_vs_rest), , drop = FALSE]
  utils::write.table(sum_df, file = sum_path, sep = "\t", quote = FALSE, row.names = FALSE)

  p_hm <- ggplot2::ggplot(sum_df, ggplot2::aes(x = group, y = geneset, fill = mean_score)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)) +
    ggplot2::labs(x = gcol, y = NULL, fill = "Mean score", title = "Gene set module scores")
  show_plot(p_hm, "geneset-heatmap", width = max(5.5, 0.75 * length(glevels) + 2.5),
            height = max(4.0, 0.4 * length(matched_sets) + 1.6))
} else {
  sum_path <- NULL
}

analysis_steps <- c(analysis_steps, "geneset")
gs_info <- list(
  resource = parsed$resource,
  n_genesets_scored = length(matched_sets),
  n_genesets_skipped = length(skipped_sets),
  genesets_scored = chr(names(matched_sets)),
  score_columns = chr(clean_cols),
  group_by = gcol,
  tables = chr(c(sum_path, cell_path)[!vapply(c(sum_path, cell_path), is.null, logical(1))])
)
cat(sprintf("geneset (scored %d sets across %d cells)\n", length(matched_sets), ncol(obj)))
