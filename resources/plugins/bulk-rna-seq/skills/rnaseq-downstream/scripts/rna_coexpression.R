#!/usr/bin/env Rscript
# rna_coexpression: Weighted Gene Co-expression Network Analysis via CRAN WGCNA
# (pickSoftThreshold, blockwiseModules/TOM, moduleEigengenes, module-trait corPvalueStudent,
# and intramodularConnectivity hub genes).

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(WGCNA)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Expression matrix TSV/CSV."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--metadata", dest = "metadata", type = "character", default = NULL, help = "Optional sample metadata with numeric/binary traits."),
    list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL, help = "Sample ID column."),
    list(flag = "--trait_cols", dest = "trait_cols", type = "character", default = NULL, help = "Comma-separated trait columns."),
    list(flag = "--top_genes", dest = "top_genes", type = "integer", default = 3000L, help = "Top variable genes by MAD."),
    list(flag = "--network_type", dest = "network_type", type = "character", default = "signed", help = "signed | unsigned | signed hybrid"),
    list(flag = "--power", dest = "power", type = "integer", default = NULL, help = "Optional manual soft-threshold power beta."),
    list(flag = "--sft_r2_cutoff", dest = "sft_r2_cutoff", type = "double", default = 0.80, help = "Scale-free topology R^2 cutoff."),
    list(flag = "--min_module_size", dest = "min_module_size", type = "integer", default = 20L, help = "Minimum module size."),
    list(flag = "--merge_cut_height", dest = "merge_cut_height", type = "double", default = 0.25, help = "Eigengene dissimilarity merge cut height.")
  ),
  description = "Weighted Gene Co-expression Network Analysis via CRAN WGCNA."
)

WGCNA::disableWGCNAThreads()
warnings_list <- character(0)

mat <- read_expression_matrix(opts$input)
if (ncol(mat) < 6L) fail(sprintf("WGCNA requires >= 6 samples (recommended >= 15); got %d.", ncol(mat)))
if (ncol(mat) < 15L) {
  warnings_list <- c(warnings_list, sprintf("Sample size n=%d is below WGCNA recommended n>=15; interpret soft-threshold and modules cautiously.", ncol(mat)))
}

val_kind <- infer_value_kind(mat)
expr_log <- to_log2_cpm(mat, val_kind)
n_genes_input <- nrow(expr_log)

# Select top variable genes by MAD/variance
gene_var <- apply(expr_log, 1L, stats::var, na.rm = TRUE)
gene_mad <- apply(expr_log, 1L, stats::mad, na.rm = TRUE)
keep <- is.finite(gene_var) & gene_var > 1e-8
if (sum(keep) < 30L) fail(sprintf("Too few variable genes (%d) for WGCNA (need >= 30).", sum(keep)))
expr_var <- expr_log[keep, , drop = FALSE]
mad_sub <- gene_mad[keep]
var_sub <- gene_var[keep]
n_keep <- min(as.integer(opts$top_genes), nrow(expr_var))
ord <- order(-mad_sub, -var_sub)[seq_len(n_keep)]
datExpr <- t(expr_var[ord, , drop = FALSE])  # samples x genes

# GoodSamplesGenes check
gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
}
if (ncol(datExpr) < 30L || nrow(datExpr) < 6L) fail("Too few genes/samples remaining after WGCNA goodSamplesGenes filtering.")

# Soft-threshold power selection
net_type <- opts$network_type
powers <- c(1:10, seq(12, 24, by = 2))
sft <- suppressWarnings(WGCNA::pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = net_type,
  verbose = 0
))
sft_df <- sft$fitIndices
sft_df$signed_r2 <- -sign(sft_df$slope) * sft_df$SFT.R.sq

if (!is.null(opts$power) && is.finite(opts$power)) {
  beta <- as.integer(opts$power)
  power_mode <- "manual"
  idx_b <- which(sft_df$Power == beta)
  sft_r2 <- if (length(idx_b) > 0L) round(sft_df$signed_r2[idx_b[[1L]]], 4L) else NA_real_
} else {
  hit <- which(sft_df$signed_r2 >= opts$sft_r2_cutoff)
  if (length(hit) > 0L) {
    beta <- as.integer(sft_df$Power[hit[[1L]]])
    sft_r2 <- round(sft_df$signed_r2[hit[[1L]]], 4L)
    power_mode <- "sft_threshold"
  } else {
    best_i <- which.max(sft_df$signed_r2)
    beta <- if (length(best_i) > 0L && is.finite(sft_df$signed_r2[best_i]) && sft_df$signed_r2[best_i] > 0.5) {
      as.integer(sft_df$Power[best_i])
    } else {
      if (net_type == "unsigned") 6L else 12L
    }
    sft_r2 <- if (length(best_i) > 0L) round(sft_df$signed_r2[best_i], 4L) else 0
    power_mode <- "fallback_default"
    warnings_list <- c(warnings_list, sprintf("No power reached SFT R^2 >= %.2f; selected beta=%d (R^2=%.3f).", opts$sft_r2_cutoff, beta, sft_r2))
  }
}

# Build co-expression modules via WGCNA::blockwiseModules
# Temporarily bind cor = WGCNA::cor in .GlobalEnv because WGCNA expects it
had_global_cor <- exists("cor", envir = .GlobalEnv, inherits = FALSE)
old_cor <- if (had_global_cor) get("cor", envir = .GlobalEnv, inherits = FALSE) else NULL
assign("cor", WGCNA::cor, envir = .GlobalEnv)
net <- tryCatch(
  suppressWarnings(WGCNA::blockwiseModules(
    datExpr,
    power = beta,
    networkType = net_type,
    TOMType = if (net_type == "unsigned") "unsigned" else "signed",
    minModuleSize = min(as.integer(opts$min_module_size), max(5L, floor(ncol(datExpr) / 4L))),
    reassignThreshold = 0,
    mergeCutHeight = as.numeric(opts$merge_cut_height),
    numericLabels = FALSE,
    pamRespectsDendro = FALSE,
    maxBlockSize = max(5000L, ncol(datExpr) + 100L),
    verbose = 0
  )),
  finally = {
    if (had_global_cor) assign("cor", old_cor, envir = .GlobalEnv) else if (exists("cor", envir = .GlobalEnv, inherits = FALSE)) rm("cor", envir = .GlobalEnv)
  }
)

module_colors <- as.character(net$colors)
names(module_colors) <- colnames(datExpr)
MEs <- net$MEs
if (!is.null(MEs) && nrow(MEs) == nrow(datExpr)) {
  rownames(MEs) <- rownames(datExpr)
}

# Intramodular connectivity (kWithin / kTotal) for hub genes
adj_mat <- WGCNA::adjacency(datExpr, power = beta, type = net_type)
k_df <- WGCNA::intramodularConnectivity(adj_mat, module_colors)
k_df$gene <- rownames(k_df)
k_df$module <- module_colors

# Module summaries
uniq_mods <- setdiff(sort(unique(module_colors)), "grey")
mod_summaries <- lapply(uniq_mods, function(mc) {
  sub_k <- k_df[k_df$module == mc, , drop = FALSE]
  sub_k <- sub_k[order(-sub_k$kWithin), , drop = FALSE]
  list(
    module = mc,
    n_genes = as.integer(nrow(sub_k)),
    top_hub_genes = as.list(utils::head(sub_k$gene, 5L))
  )
})

# Optional module-trait associations
trait_assoc <- data.frame()
mt_cor_mat <- NULL
mt_p_mat <- NULL
if (!is.null(opts$metadata) && nzchar(opts$metadata) && ncol(MEs) > 0L) {
  md_info <- read_metadata_table(opts$metadata, opts$sample_col)
  md <- md_info$df
  scol <- md_info$sample_col
  shared <- intersect(rownames(datExpr), md[[scol]])
  if (length(shared) >= 6L) {
    md_al <- md[match(shared, md[[scol]]), , drop = FALSE]
    tcols <- split_csv_arg(opts$trait_cols)
    if (length(tcols) == 0L) tcols <- setdiff(colnames(md_al), scol)
    trait_mat_list <- list()
    for (tc in tcols) {
      if (!(tc %in% colnames(md_al))) next
      v <- md_al[[tc]]
      num <- suppressWarnings(as.numeric(v))
      if (all(is.finite(num)) && stats::sd(num) > 1e-12) {
        trait_mat_list[[tc]] <- num
      } else {
        lvls <- unique(trimws(as.character(v[!is.na(v)])))
        if (length(lvls) == 2L) {
          trait_mat_list[[paste0(tc, "_", lvls[[2L]])]] <- as.numeric(trimws(as.character(v)) == lvls[[2L]])
        }
      }
    }
    if (length(trait_mat_list) > 0L) {
      trait_df <- as.data.frame(trait_mat_list, row.names = shared, check.names = FALSE)
      ME_sub <- MEs[shared, , drop = FALSE]
      mt_cor <- stats::cor(ME_sub, trait_df, use = "pairwise.complete.obs")
      mt_p <- WGCNA::corPvalueStudent(mt_cor, nrow(ME_sub))
      mt_cor_mat <- mt_cor
      mt_p_mat <- mt_p
      rows_t <- list()
      for (r in rownames(mt_cor)) {
        for (c in colnames(mt_cor)) {
          rows_t[[length(rows_t) + 1L]] <- data.frame(
            module = sub("^ME", "", r),
            trait = c,
            cor = round(as.numeric(mt_cor[r, c]), 4L),
            p_value = as.numeric(mt_p[r, c]),
            stringsAsFactors = FALSE
          )
        }
      }
      trait_assoc <- do.call(rbind, rows_t)
      trait_assoc$q_value <- bh_fdr(trait_assoc$p_value)
      trait_assoc <- trait_assoc[order(trait_assoc$p_value, -abs(trait_assoc$cor)), , drop = FALSE]
    }
  }
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

assign_df <- data.frame(
  gene = k_df$gene,
  module = k_df$module,
  kTotal = round(k_df$kTotal, 4L),
  kWithin = round(k_df$kWithin, 4L),
  stringsAsFactors = FALSE
)
assign_tsv <- file.path(outdir, "wgcna-modules.tsv")
write_tsv_utf8(assign_df, assign_tsv)

me_df <- cbind(data.frame(sample = rownames(MEs), stringsAsFactors = FALSE), as.data.frame(round(MEs, 5L), check.names = FALSE))
me_tsv <- file.path(outdir, "wgcna-eigengenes.tsv")
write_tsv_utf8(me_df, me_tsv)

trait_tsv <- NULL
trait_hm_png <- NULL
if (nrow(trait_assoc) > 0L) {
  trait_tsv <- file.path(outdir, "wgcna-module-traits.tsv")
  write_tsv_utf8(trait_assoc, trait_tsv)
  if (!is.null(mt_cor_mat) && nrow(mt_cor_mat) >= 1L && ncol(mt_cor_mat) >= 1L) {
    trait_hm_png <- file.path(outdir, "wgcna-module-trait-heatmap.png")
    disp_txt <- matrix(sprintf("%.2f\n(%.1e)", mt_cor_mat, mt_p_mat), nrow = nrow(mt_cor_mat), ncol = ncol(mt_cor_mat))
    open_png_device(trait_hm_png, width = max(6.5, 0.9 * ncol(mt_cor_mat) + 3.2), height = max(4.8, 0.45 * nrow(mt_cor_mat) + 2.2))
    pheatmap::pheatmap(
      mt_cor_mat,
      display_numbers = disp_txt,
      cluster_rows = nrow(mt_cor_mat) >= 2L,
      cluster_cols = ncol(mt_cor_mat) >= 2L,
      breaks = seq(-1, 1, length.out = 101L),
      color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9L, "RdBu")))(100L),
      main = "WGCNA Module-Trait Correlations"
    )
    invisible(grDevices::dev.off())
  }
}

# Plot SFT curve
sft_png <- file.path(outdir, "wgcna-soft-threshold.png")
p_sft <- ggplot2::ggplot(sft_df, ggplot2::aes(x = Power, y = signed_r2)) +
  ggplot2::geom_line(color = "#2563EB", linewidth = 0.9) +
  ggplot2::geom_point(size = 2.6, color = "#1D4ED8") +
  ggplot2::geom_hline(yintercept = opts$sft_r2_cutoff, linetype = "dashed", color = "#E11D48") +
  ggplot2::geom_vline(xintercept = beta, linetype = "dotted", color = "#0F766E") +
  ggplot2::labs(
    title = sprintf("WGCNA Scale-Free Topology Fit (selected beta=%d, R2=%.3f)", beta, sft_r2),
    x = "Soft Threshold (power)",
    y = "Scale-Free Topology Model Fit (signed R^2)"
  ) + theme_phi()
save_ggplot(p_sft, sft_png, width = 7.4, height = 4.8)

inputs_used <- c(opts$input, opts$metadata %||% "")
params_used <- list(top_genes = ncol(datExpr), network_type = net_type, power = beta, min_module_size = opts$min_module_size, engine = "WGCNA")
artifacts <- list(
  write_artifact(assign_tsv, "rna_coexpression", "WGCNA gene-to-module assignments and kWithin", inputs = inputs_used, parameters = params_used, shape = dim(assign_df)),
  write_artifact(me_tsv, "rna_coexpression", "WGCNA module eigengenes", inputs = inputs_used, parameters = params_used, shape = dim(me_df)),
  write_artifact(sft_png, "rna_coexpression", "WGCNA soft-thresholding fit plot", inputs = inputs_used, parameters = params_used)
)
if (!is.null(trait_tsv)) {
  artifacts[[length(artifacts) + 1L]] <- write_artifact(trait_tsv, "rna_coexpression", "WGCNA module-trait correlations", inputs = inputs_used, parameters = params_used, shape = dim(trait_assoc))
}
if (!is.null(trait_hm_png)) {
  artifacts[[length(artifacts) + 1L]] <- write_artifact(trait_hm_png, "rna_coexpression", "WGCNA module-trait correlation heatmap", inputs = inputs_used, parameters = params_used)
}

n_unassigned <- sum(module_colors == "grey")
emit(list(
  status = "ok",
  tool = "rna_coexpression",
  engine = "WGCNA::blockwiseModules",
  inferred_value_kind = val_kind,
  n_samples = as.integer(nrow(datExpr)),
  n_genes_input = as.integer(n_genes_input),
  n_genes_network = as.integer(ncol(datExpr)),
  n_genes_assigned = as.integer(ncol(datExpr) - n_unassigned),
  n_genes_unassigned = as.integer(n_unassigned),
  network_type = net_type,
  selected_power = as.integer(beta),
  power_selection_mode = power_mode,
  scale_free_r2 = sft_r2,
  n_modules = as.integer(length(uniq_mods)),
  modules = mod_summaries,
  top_trait_associations = if (nrow(trait_assoc) > 0L) utils::head(trait_assoc, 15L) else list(),
  outputs = list(
    modules_table = assign_tsv,
    eigengenes_table = me_tsv,
    module_traits_table = trait_tsv,
    module_trait_heatmap = trait_hm_png,
    sft_figure = sft_png
  ),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
