#!/usr/bin/env Rscript
# mo_rna_protein.R — RNA-Protein 9-quadrant DE concordance & across-sample gene-wise Spearman correlation.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--rna_de", dest = "rna_de", type = "character", default = NULL,
       help = "RNA differential expression table (gene, log2FC, padj/FDR)"),
  list(flag = "--prot_de", dest = "prot_de", type = "character", default = NULL,
       help = "Protein differential abundance table (gene/protein, log2FC, padj/FDR)"),
  list(flag = "--rna_matrix", dest = "rna_matrix", type = "character", default = NULL,
       help = "Optional matched-sample RNA expression matrix (features x samples)"),
  list(flag = "--prot_matrix", dest = "prot_matrix", type = "character", default = NULL,
       help = "Optional matched-sample Protein abundance matrix (features x samples)"),
  list(flag = "--gene_map", dest = "gene_map", type = "character", default = NULL,
       help = "Optional 2-column TSV/CSV mapping protein ID (col 1) -> RNA gene symbol (col 2)"),
  list(flag = "--rna_fc_cutoff", dest = "rna_fc_cutoff", type = "double", default = 1.0,
       help = "Absolute log2FC cutoff for RNA DE (default 1.0)"),
  list(flag = "--prot_fc_cutoff", dest = "prot_fc_cutoff", type = "double", default = 0.585,
       help = "Absolute log2FC cutoff for Protein DE (default 0.585 = 1.5-fold)"),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "FDR/padj threshold (default 0.05)"),
  list(flag = "--top_labels", dest = "top_labels", type = "integer", default = 15L,
       help = "Number of top extreme genes to label on 9-quadrant plot"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/rna_protein",
       help = "Output directory")
), description = "RNA-protein 9-quadrant DE concordance and across-sample gene-wise Spearman correlation.")

if (is.null(opts$rna_de) && is.null(opts$rna_matrix)) {
  fail("Provide at least (--rna_de and --prot_de) or (--rna_matrix and --prot_matrix).")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# Optional protein->gene mapping
prot_map <- NULL
if (!is.null(opts$gene_map) && nzchar(opts$gene_map)) {
  gm <- read_table_auto(opts$gene_map)
  if (ncol(gm) >= 2L) {
    prot_map <- setNames(as.character(gm[[2L]]), as.character(gm[[1L]]))
  }
}

map_prot_ids <- function(ids) {
  ids <- as.character(ids)
  if (is.null(prot_map)) return(ids)
  mapped <- unname(prot_map[ids])
  ifelse(is.na(mapped) | !nzchar(mapped), ids, mapped)
}

pick_col <- function(df, candidates, label) {
  lc <- tolower(colnames(df))
  for (cand in candidates) {
    idx <- which(lc == tolower(cand))
    if (length(idx) > 0L) return(colnames(df)[[idx[[1L]]]])
  }
  fail(paste0("Could not detect ", label, " column. Available: ", paste(colnames(df), collapse = ", ")))
}

de_summary <- NULL
cor_summary <- NULL
artifacts <- list()

# 1. Nine-quadrant DE concordance
if (!is.null(opts$rna_de) && !is.null(opts$prot_de)) {
  rna_df <- read_table_auto(opts$rna_de)
  prot_df <- read_table_auto(opts$prot_de)

  rg_col <- pick_col(rna_df, c("gene", "gene_symbol", "symbol", "feature", "id", colnames(rna_df)[[1L]]), "RNA gene")
  rl_col <- pick_col(rna_df, c("log2FoldChange", "logFC", "log2FC", "lfc"), "RNA log2FC")
  rp_col <- pick_col(rna_df, c("padj", "adj.P.Val", "FDR", "qvalue", "fdr", "pvalue", "P.Value"), "RNA FDR")

  pg_col <- pick_col(prot_df, c("gene", "gene_symbol", "symbol", "protein", "feature", "id", colnames(prot_df)[[1L]]), "Protein ID")
  pl_col <- pick_col(prot_df, c("log2FoldChange", "logFC", "log2FC", "lfc"), "Protein log2FC")
  pp_col <- pick_col(prot_df, c("sca.adj.pval", "padj", "adj.P.Val", "FDR", "qvalue", "fdr", "pvalue", "P.Value"), "Protein FDR")

  r_sub <- data.frame(
    gene = as.character(rna_df[[rg_col]]),
    rna_log2fc = suppressWarnings(as.numeric(rna_df[[rl_col]])),
    rna_fdr = suppressWarnings(as.numeric(rna_df[[rp_col]])),
    stringsAsFactors = FALSE
  )
  p_sub <- data.frame(
    gene = map_prot_ids(prot_df[[pg_col]]),
    prot_log2fc = suppressWarnings(as.numeric(prot_df[[pl_col]])),
    prot_fdr = suppressWarnings(as.numeric(prot_df[[pp_col]])),
    stringsAsFactors = FALSE
  )
  r_sub <- r_sub[is.finite(r_sub$rna_log2fc) & !is.na(r_sub$gene), , drop = FALSE]
  p_sub <- p_sub[is.finite(p_sub$prot_log2fc) & !is.na(p_sub$gene), , drop = FALSE]
  r_sub <- r_sub[!duplicated(r_sub$gene), , drop = FALSE]
  p_sub <- p_sub[!duplicated(p_sub$gene), , drop = FALSE]

  merged <- merge(r_sub, p_sub, by = "gene")
  if (nrow(merged) < 5L) fail(paste0("Too few overlapping genes between RNA DE and Protein DE (n=", nrow(merged), "). Provide --gene_map if IDs differ."))

  r_sig <- is.finite(merged$rna_fdr) & merged$rna_fdr <= opts$fdr_cutoff & abs(merged$rna_log2fc) >= opts$rna_fc_cutoff
  p_sig <- is.finite(merged$prot_fdr) & merged$prot_fdr <= opts$fdr_cutoff & abs(merged$prot_log2fc) >= opts$prot_fc_cutoff

  r_dir <- ifelse(!r_sig, 0L, ifelse(merged$rna_log2fc > 0, 1L, -1L))
  p_dir <- ifelse(!p_sig, 0L, ifelse(merged$prot_log2fc > 0, 1L, -1L))

  merged$quadrant <- ifelse(r_dir == 1L & p_dir == 1L, "concordant_up",
                     ifelse(r_dir == -1L & p_dir == -1L, "concordant_down",
                     ifelse(r_dir == 1L & p_dir == -1L, "discordant_rna_up_prot_down",
                     ifelse(r_dir == -1L & p_dir == 1L, "discordant_rna_down_prot_up",
                     ifelse(r_dir == 1L & p_dir == 0L, "rna_only_up_buffered",
                     ifelse(r_dir == -1L & p_dir == 0L, "rna_only_down_buffered",
                     ifelse(r_dir == 0L & p_dir == 1L, "protein_only_up_post_tx",
                     ifelse(r_dir == 0L & p_dir == -1L, "protein_only_down_post_tx", "unchanged"))))))))

  ct <- suppressWarnings(cor.test(merged$rna_log2fc, merged$prot_log2fc, method = "spearman", exact = FALSE))
  q_tbl <- table(merged$quadrant)
  q_counts <- as.list(as.integer(q_tbl))
  names(q_counts) <- names(q_tbl)

  q_tsv <- file.path(opts$output_dir, "rna_protein_9quadrant.tsv")
  data.table::fwrite(merged, q_tsv, sep = "\t")
  artifacts$nine_quadrant_tsv <- write_artifact(
    q_tsv, tool = "mo_rna_protein.R", title = "RNA-Protein 9-Quadrant Concordance Table",
    inputs = c(opts$rna_de, opts$prot_de)
  )

  # 9-quadrant scatter plot
  q_cols <- c(
    concordant_up = "#C0392B",
    concordant_down = "#1B4F72",
    discordant_rna_up_prot_down = "#7D3C98",
    discordant_rna_down_prot_up = "#D4AC0D",
    rna_only_up_buffered = "#E67E22",
    rna_only_down_buffered = "#2E86C1",
    protein_only_up_post_tx = "#1E8449",
    protein_only_down_post_tx = "#16A085",
    unchanged = "#CBD5E0"
  )
  merged$dist_origin <- sqrt(merged$rna_log2fc^2 + merged$prot_log2fc^2)
  sig_rows <- merged[merged$quadrant != "unchanged", , drop = FALSE]
  lbl_df <- head(sig_rows[order(sig_rows$dist_origin, decreasing = TRUE), , drop = FALSE], opts$top_labels)

  p9 <- ggplot(merged, aes(x = rna_log2fc, y = prot_log2fc, color = quadrant)) +
    geom_point(data = subset(merged, quadrant == "unchanged"), alpha = 0.35, size = 1.1) +
    geom_point(data = subset(merged, quadrant != "unchanged"), alpha = 0.85, size = 1.8) +
    geom_vline(xintercept = c(-opts$rna_fc_cutoff, opts$rna_fc_cutoff), linetype = "dashed", color = "#4A5568", linewidth = 0.4) +
    geom_hline(yintercept = c(-opts$prot_fc_cutoff, opts$prot_fc_cutoff), linetype = "dashed", color = "#4A5568", linewidth = 0.4) +
    ggrepel::geom_text_repel(data = lbl_df, aes(label = gene), size = 2.9, max.overlaps = 20, show.legend = FALSE) +
    scale_color_manual(values = q_cols) +
    labs(
      title = "RNA vs Protein 9-Quadrant Regulatory Concordance",
      subtitle = sprintf("n = %d shared genes | Spearman rho = %.3f (p = %.2e)",
                         nrow(merged), unname(ct$estimate), ct$p.value),
      x = "RNA log2 Fold Change", y = "Protein log2 Fold Change", color = "Quadrant"
    ) +
    theme_phi() +
    theme(legend.position = "right")

  p9_path <- file.path(opts$output_dir, "nine-quadrant.png")
  save_png(p9, p9_path, width = 9.5, height = 6.5)
  artifacts$nine_quadrant_png <- write_artifact(
    p9_path, tool = "mo_rna_protein.R", title = "RNA-Protein 9-Quadrant Scatter Plot",
    inputs = c(opts$rna_de, opts$prot_de)
  )

  de_summary <- list(
    n_shared_genes = nrow(merged),
    spearman_rho = round(unname(ct$estimate), 4),
    spearman_pvalue = signif(ct$p.value, 4),
    quadrant_counts = q_counts
  )
}

# 2. Across-sample gene-wise Spearman correlation
if (!is.null(opts$rna_matrix) && !is.null(opts$prot_matrix)) {
  rmat <- read_matrix_table(opts$rna_matrix)
  pmat <- read_matrix_table(opts$prot_matrix)
  rownames(pmat) <- make.unique(map_prot_ids(rownames(pmat)))

  shared_s <- intersect(colnames(rmat), colnames(pmat))
  shared_g <- intersect(rownames(rmat), rownames(pmat))
  if (length(shared_s) < 5L || length(shared_g) < 5L) {
    fail(paste0("Insufficient overlap for sample-level correlation: ", length(shared_s), " samples, ", length(shared_g), " genes."))
  }
  rmat <- rmat[shared_g, shared_s, drop = FALSE]
  pmat <- pmat[shared_g, shared_s, drop = FALSE]

  res_list <- lapply(shared_g, function(g) {
    x <- rmat[g, ]; y <- pmat[g, ]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 5L || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
      return(data.frame(gene = g, n_samples = sum(ok), spearman_r = NA_real_, pvalue = NA_real_, stringsAsFactors = FALSE))
    }
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    data.frame(gene = g, n_samples = sum(ok), spearman_r = unname(ct$estimate), pvalue = ct$p.value, stringsAsFactors = FALSE)
  })
  cor_df <- do.call(rbind, res_list)
  cor_df$fdr <- p.adjust(cor_df$pvalue, method = "BH")
  cor_df <- cor_df[order(cor_df$fdr, -abs(cor_df$spearman_r)), , drop = FALSE]

  cor_tsv <- file.path(opts$output_dir, "genewise_mrna_protein_correlation.tsv")
  data.table::fwrite(cor_df, cor_tsv, sep = "\t")
  artifacts$genewise_cor_tsv <- write_artifact(
    cor_tsv, tool = "mo_rna_protein.R", title = "Gene-wise mRNA-Protein Spearman Correlation",
    inputs = c(opts$rna_matrix, opts$prot_matrix)
  )

  valid <- cor_df[is.finite(cor_df$spearman_r), , drop = FALSE]
  med_r <- median(valid$spearman_r, na.rm = TRUE)
  n_pos_sig <- sum(valid$fdr <= opts$fdr_cutoff & valid$spearman_r > 0, na.rm = TRUE)
  n_neg_sig <- sum(valid$fdr <= opts$fdr_cutoff & valid$spearman_r < 0, na.rm = TRUE)

  ph <- ggplot(valid, aes(x = spearman_r)) +
    geom_histogram(bins = 35, fill = "#1B4F72", color = "white", alpha = 0.85) +
    geom_vline(xintercept = med_r, color = "#C0392B", linetype = "dashed", linewidth = 0.9) +
    labs(
      title = "Across-Sample Gene-wise mRNA-Protein Correlation",
      subtitle = sprintf("n = %d genes across %d samples | Median rho = %.3f | Sig+ = %d, Sig- = %d (FDR <= %.2f)",
                         nrow(valid), length(shared_s), med_r, n_pos_sig, n_neg_sig, opts$fdr_cutoff),
      x = "Gene-wise Spearman rho", y = "Gene Count"
    ) +
    theme_phi()

  ph_path <- file.path(opts$output_dir, "genewise-cor-hist.png")
  save_png(ph, ph_path, width = 7.5, height = 5)
  artifacts$genewise_cor_png <- write_artifact(
    ph_path, tool = "mo_rna_protein.R", title = "Gene-wise mRNA-Protein Correlation Histogram",
    inputs = c(opts$rna_matrix, opts$prot_matrix)
  )

  cor_summary <- list(
    n_shared_samples = length(shared_s),
    n_genes_tested = nrow(valid),
    median_spearman_r = round(med_r, 4),
    n_sig_positive = as.integer(n_pos_sig),
    n_sig_negative = as.integer(n_neg_sig)
  )
}

emit(list(
  tool = "mo_rna_protein.R",
  de_concordance = de_summary,
  sample_level_correlation = cor_summary,
  artifacts = artifacts
))
