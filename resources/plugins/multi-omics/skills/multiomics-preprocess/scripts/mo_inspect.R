#!/usr/bin/env Rscript
# mo_inspect.R — Multi-block cohort alignment, barcode prefix, missingness, and scale audit.

suppressPackageStartupMessages({
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--matrices", dest = "matrices", type = "character", default = NULL,
       help = "Comma-separated named matrices: name=path,name2=path2"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Optional grouping column in metadata"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = NULL,
       help = "Optional output directory for audit table and overlap plot")
), description = "Audit 2+ multi-omics matrices for shared samples, barcode prefixes, scales, and missingness.")

if (is.null(opts$matrices) || !nzchar(opts$matrices)) fail("--matrices is required (e.g. rna=rna.tsv,protein=prot.tsv).")

mat_paths <- parse_named_matrices(opts$matrices)
mats <- lapply(mat_paths, read_matrix_table)
mod_names <- names(mats)

sample_lists <- lapply(mats, colnames)
shared_samples <- Reduce(intersect, sample_lists)
union_samples <- Reduce(union, sample_lists)

# Detect TCGA-style 12-char patient barcode prefix mismatch when direct overlap is 0
barcode_hint <- NULL
if (length(shared_samples) == 0L) {
  prefixes <- lapply(sample_lists, function(s) substr(s, 1L, 12L))
  prefix_shared <- Reduce(intersect, prefixes)
  if (length(prefix_shared) > 0L) {
    barcode_hint <- paste0(
      "Direct sample overlap is 0, but ", length(prefix_shared),
      " sample IDs match on their 12-character prefix (e.g. TCGA-XX-YYYY). Harmonize barcodes before integration."
    )
  }
}

modalities_info <- lapply(mod_names, function(nm) {
  m <- mats[[nm]]
  n_total <- length(m)
  n_na <- sum(!is.finite(m))
  scale_type <- infer_matrix_scale(m)
  vals <- m[is.finite(m)]
  list(
    modality = nm,
    path = mat_paths[[nm]],
    n_features = nrow(m),
    n_samples = ncol(m),
    missing_fraction = round(if (n_total > 0L) n_na / n_total else 0, 5),
    inferred_scale = scale_type,
    value_min = if (length(vals) > 0L) round(min(vals), 4) else NA_real_,
    value_median = if (length(vals) > 0L) round(median(vals), 4) else NA_real_,
    value_max = if (length(vals) > 0L) round(max(vals), 4) else NA_real_
  )
})
names(modalities_info) <- mod_names

# Pairwise feature overlap
feat_overlap <- list()
if (length(mod_names) >= 2L) {
  for (i in seq_len(length(mod_names) - 1L)) {
    for (j in seq(i + 1L, length(mod_names))) {
      m1 <- mod_names[[i]]; m2 <- mod_names[[j]]
      ov <- length(intersect(rownames(mats[[m1]]), rownames(mats[[m2]])))
      feat_overlap[[paste0(m1, "_vs_", m2)]] <- ov
    }
  }
}

# Metadata & group audit
group_counts <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- load_metadata(opts$metadata, opts$sample_col)
  shared_samples <- intersect(shared_samples, rownames(meta))
  if (!is.null(opts$group_col) && opts$group_col %in% colnames(meta) && length(shared_samples) > 0L) {
    tbl <- table(meta[shared_samples, opts$group_col])
    group_counts <- as.list(as.integer(tbl))
    names(group_counts) <- names(tbl)
  }
}

warnings_list <- character(0)
if (length(shared_samples) < 6L) {
  warnings_list <- c(warnings_list, paste0("Only ", length(shared_samples), " shared samples across all modalities; complete-case integration requires >=6 samples (consider local/modules/mofa2-train for partial/missing-view modeling)."))
}
for (nm in mod_names) {
  sc <- modalities_info[[nm]]$inferred_scale
  if (sc == "raw_counts") {
    warnings_list <- c(warnings_list, paste0("Modality '", nm, "' looks like raw counts; normalize (VST/log2-CPM/TMM) before cross-omics integration."))
  } else if (sc == "relative_compositional") {
    warnings_list <- c(warnings_list, paste0("Modality '", nm, "' looks compositional (relative abundances); pass CLR transform in downstream tools."))
  }
}

artifacts <- list()
if (!is.null(opts$output_dir) && nzchar(opts$output_dir)) {
  dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
  summary_df <- do.call(rbind, lapply(modalities_info, function(x) {
    data.frame(
      modality = x$modality,
      n_features = x$n_features,
      n_samples = x$n_samples,
      missing_fraction = x$missing_fraction,
      inferred_scale = x$inferred_scale,
      value_min = x$value_min,
      value_median = x$value_median,
      value_max = x$value_max,
      stringsAsFactors = FALSE
    )
  }))
  tsv_path <- file.path(opts$output_dir, "multiomics_cohort_audit.tsv")
  data.table::fwrite(summary_df, tsv_path, sep = "\t")
  artifacts$cohort_audit_tsv <- write_artifact(
    tsv_path, tool = "mo_inspect.R", title = "Multi-Omics Cohort Audit Table",
    inputs = unname(unlist(mat_paths))
  )

  # Sample availability matrix plot
  pres_df <- do.call(rbind, lapply(mod_names, function(nm) {
    data.frame(sample = union_samples, modality = nm,
               present = union_samples %in% sample_lists[[nm]], stringsAsFactors = FALSE)
  }))
  bar_df <- data.frame(
    category = c(mod_names, "Shared (All)"),
    n_samples = c(vapply(sample_lists, length, integer(1L)), length(shared_samples)),
    kind = c(rep("Modality", length(mod_names)), "Intersection"),
    stringsAsFactors = FALSE
  )
  bar_df$category <- factor(bar_df$category, levels = bar_df$category)
  p <- ggplot(bar_df, aes(x = category, y = n_samples, fill = kind)) +
    geom_col(width = 0.65, color = "black", linewidth = 0.3) +
    geom_text(aes(label = n_samples), vjust = -0.4, size = 3.6, fontface = "bold") +
    scale_fill_manual(values = c(Modality = "#1B4F72", Intersection = "#1E8449")) +
    labs(title = "Multi-Omics Cohort Sample Alignment",
         subtitle = paste0("Union: ", length(union_samples), " samples | Complete-case intersection: ", length(shared_samples)),
         x = NULL, y = "Number of Samples", fill = NULL) +
    theme_phi() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top")

  png_path <- file.path(opts$output_dir, "cohort_sample_alignment.png")
  save_png(p, png_path, width = 7.5, height = 5)
  artifacts$cohort_alignment_png <- write_artifact(
    png_path, tool = "mo_inspect.R", title = "Multi-Omics Cohort Sample Alignment",
    inputs = unname(unlist(mat_paths))
  )
}

emit(list(
  tool = "mo_inspect.R",
  n_modalities = length(mod_names),
  n_union_samples = length(union_samples),
  n_shared_samples = length(shared_samples),
  shared_samples_preview = head(shared_samples, 10L),
  barcode_prefix_hint = barcode_hint,
  modalities = modalities_info,
  pairwise_feature_overlap = feat_overlap,
  group_counts = group_counts,
  warnings = as.list(warnings_list),
  artifacts = artifacts
))
