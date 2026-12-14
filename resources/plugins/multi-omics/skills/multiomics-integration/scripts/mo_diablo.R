#!/usr/bin/env Rscript
# mo_diablo.R — Supervised sparse multi-omics integration via mixOmics::block.splsda (DIABLO)
# with M-fold cross-validation (perf), consensus biomarker panel, and cross-omics Circos plot.

suppressPackageStartupMessages({
  library(mixOmics)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--matrices", dest = "matrices", type = "character", default = NULL,
       help = "Comma-separated named matrices: name=path,name2=path2"),
  list(flag = "--transforms", dest = "transforms", type = "character", default = NULL,
       help = "Optional per-modality transforms: rna=zscore,microbiome=clr"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV containing outcome/group_col"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Supervised outcome/class column in metadata (required, >=2 classes)"),
  list(flag = "--ncomp", dest = "ncomp", type = "integer", default = 2L,
       help = "Number of DIABLO components (default 2)"),
  list(flag = "--keep_x", dest = "keep_x", type = "integer", default = 25L,
       help = "Number of selected features per modality per component (default 25)"),
  list(flag = "--design_weight", dest = "design_weight", type = "double", default = 0.1,
       help = "Off-diagonal block coupling weight in DIABLO design matrix (0.1 = predictive, 0.5-1.0 = correlation-focused)"),
  list(flag = "--folds", dest = "folds", type = "integer", default = 5L,
       help = "Number of CV folds for mixOmics::perf (auto-clamped to smallest class size)"),
  list(flag = "--nrepeat", dest = "nrepeat", type = "integer", default = 5L,
       help = "Number of CV repeats for mixOmics::perf (default 5)"),
  list(flag = "--circos_cutoff", dest = "circos_cutoff", type = "double", default = 0.7,
       help = "Correlation cutoff for cross-omics Circos plot (default 0.7)"),
  list(flag = "--max_features", dest = "max_features", type = "integer", default = 1000L,
       help = "Pre-filter top variable features per modality (default 1000)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/diablo",
       help = "Output directory")
), description = "Supervised sparse multi-omics biomarker integration via mixOmics DIABLO (block.splsda).")

if (is.null(opts$matrices) || is.null(opts$metadata) || is.null(opts$group_col)) {
  fail("--matrices, --metadata, and --group_col are all required for supervised DIABLO.")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat_paths <- parse_named_matrices(opts$matrices)
mats_raw <- lapply(mat_paths, read_matrix_table)
mod_names <- names(mats_raw)
meta <- load_metadata(opts$metadata, opts$sample_col)
if (!(opts$group_col %in% colnames(meta))) fail(paste0("group_col '", opts$group_col, "' not found in metadata."))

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

shared_s <- Reduce(intersect, c(lapply(mats_raw, colnames), list(rownames(meta))))
Y <- factor(as.character(meta[shared_s, opts$group_col]))
ok_y <- !is.na(Y) & nzchar(as.character(Y))
shared_s <- shared_s[ok_y]
Y <- droplevels(Y[ok_y])

if (length(shared_s) < 10L || nlevels(Y) < 2L) {
  fail(paste0("DIABLO requires >=10 shared samples and >=2 outcome classes (found N=", length(shared_s), ", classes=", nlevels(Y), ")."))
}

X_list <- list()
keepX_list <- list()
ncomp <- min(as.integer(opts$ncomp), length(shared_s) - 2L)

for (nm in mod_names) {
  m <- impute_row_median(mats_raw[[nm]][, shared_s, drop = FALSE])
  v <- apply(m, 1L, var, na.rm = TRUE)
  m <- m[is.finite(v) & v > 0, , drop = FALSE]
  m <- top_var_features(m, opts$max_features)
  if (tx_map[[nm]] == "clr") {
    m <- transform_matrix(m, "clr")
    m <- transform_matrix(m, "zscore")
  } else {
    m <- transform_matrix(m, tx_map[[nm]])
  }
  X_list[[nm]] <- t(m)
  keepX_list[[nm]] <- rep(min(as.integer(opts$keep_x), nrow(m)), ncomp)
}

design <- matrix(opts$design_weight, ncol = length(X_list), nrow = length(X_list),
                 dimnames = list(mod_names, mod_names))
diag(design) <- 0

set.seed(42L)
diablo_fit <- mixOmics::block.splsda(X = X_list, Y = Y, ncomp = ncomp, keepX = keepX_list, design = design)

# Cross-validation performance
min_cls <- min(table(Y))
n_folds <- max(2L, min(as.integer(opts$folds), as.integer(min_cls)))
cv_ber <- NULL
perf_res <- tryCatch({
  mixOmics::perf(diablo_fit, validation = "Mfold", folds = n_folds, nrepeat = as.integer(opts$nrepeat), progressBar = FALSE)
}, error = function(e) NULL)

if (!is.null(perf_res) && !is.null(perf_res$WeightedVote.error.rate$centroids.dist)) {
  ber_mat <- perf_res$WeightedVote.error.rate$centroids.dist
  if ("Overall.BER" %in% rownames(ber_mat)) {
    cv_ber <- round(as.numeric(ber_mat["Overall.BER", ]), 4)
    names(cv_ber) <- colnames(ber_mat)
  }
}

# Extract selected biomarkers across blocks & components
sel_rows <- list()
for (nm in mod_names) {
  for (k in seq_len(ncomp)) {
    sv <- mixOmics::selectVar(diablo_fit, block = nm, comp = k)[[nm]]$value
    if (!is.null(sv) && nrow(sv) > 0L) {
      sel_rows[[length(sel_rows) + 1L]] <- data.frame(
        modality = nm,
        component = paste0("Comp", k),
        feature = rownames(sv),
        loading = round(as.numeric(sv[, 1L]), 5),
        stringsAsFactors = FALSE
      )
    }
  }
}
sel_df <- do.call(rbind, sel_rows)
sel_tsv <- file.path(opts$output_dir, "diablo_selected_biomarkers.tsv")
data.table::fwrite(sel_df, sel_tsv, sep = "\t")

# Consensus variates across blocks (mean of block variates per sample)
var_list <- lapply(mod_names, function(nm) diablo_fit$variates[[nm]][, seq_len(ncomp), drop = FALSE])
mean_var <- Reduce("+", var_list) / length(var_list)
var_df <- cbind(
  data.frame(sample = shared_s, group = as.character(Y), stringsAsFactors = FALSE),
  as.data.frame(mean_var)
)
colnames(var_df)[-(1:2)] <- paste0("Comp", seq_len(ncomp))
var_tsv <- file.path(opts$output_dir, "diablo_consensus_variates.tsv")
data.table::fwrite(var_df, var_tsv, sep = "\t")

artifacts <- list(
  selected_biomarkers_tsv = write_artifact(sel_tsv, tool = "mo_diablo.R",
                                           title = "DIABLO Selected Multi-Omics Biomarkers",
                                           inputs = c(unname(unlist(mat_paths)), opts$metadata)),
  consensus_variates_tsv = write_artifact(var_tsv, tool = "mo_diablo.R",
                                          title = "DIABLO Consensus Sample Variates",
                                          inputs = c(unname(unlist(mat_paths)), opts$metadata))
)

# Plot 1: Consensus variate scatter
if (ncomp >= 2L) {
  p_sc <- ggplot(var_df, aes(x = Comp1, y = Comp2, color = group)) +
    geom_point(size = 2.8, alpha = 0.9) +
    stat_ellipse(level = 0.68, linetype = "dashed", linewidth = 0.5) +
    scale_color_manual(values = PHI_PALETTE) +
    labs(
      title = "DIABLO Supervised Multi-Omics Consensus Space",
      subtitle = paste0("Outcome: ", opts$group_col, " | ", length(mod_names), " blocks | ",
                        if (!is.null(cv_ber)) paste0("CV BER (Comp", ncomp, ") = ", tail(cv_ber, 1L)) else "CV skipped"),
      x = "Consensus Component 1", y = "Consensus Component 2", color = opts$group_col
    ) +
    theme_phi()
  sc_png <- file.path(opts$output_dir, "diablo_consensus_scatter.png")
  save_png(p_sc, sc_png, width = 7.8, height = 5.5)
  artifacts$consensus_scatter_png <- write_artifact(
    sc_png, tool = "mo_diablo.R", title = "DIABLO Consensus Scatter Plot",
    inputs = c(unname(unlist(mat_paths)), opts$metadata)
  )
}

# Plot 2: Cross-omics Circos correlation plot
circos_png <- file.path(opts$output_dir, "diablo_circos_plot.png")
circos_ok <- tryCatch({
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(circos_png, width = 8, height = 8, units = "in", res = 300)
  } else {
    png(circos_png, width = 8, height = 8, units = "in", res = 300)
  }
  mixOmics::circosPlot(diablo_fit, cutoff = opts$circos_cutoff, line = TRUE,
                       color.blocks = PHI_PALETTE[seq_len(length(mod_names))],
                       size.labels = 1.2, size.variables = 0.65)
  dev.off()
  TRUE
}, error = function(e) {
  try(dev.off(), silent = TRUE)
  FALSE
})
if (isTRUE(circos_ok) && file.exists(circos_png)) {
  artifacts$circos_png <- write_artifact(
    circos_png, tool = "mo_diablo.R", title = "DIABLO Cross-Omics Circos Plot",
    inputs = c(unname(unlist(mat_paths)), opts$metadata)
  )
}

emit(list(
  tool = "mo_diablo.R",
  method = "mixOmics::block.splsda",
  n_shared_samples = length(shared_s),
  n_modalities = length(mod_names),
  outcome_col = opts$group_col,
  classes = as.list(as.integer(table(Y))),
  ncomp = ncomp,
  cv_folds = n_folds,
  cv_weighted_ber = if (!is.null(cv_ber)) as.list(cv_ber) else NULL,
  n_selected_biomarkers = nrow(sel_df),
  artifacts = artifacts
))
