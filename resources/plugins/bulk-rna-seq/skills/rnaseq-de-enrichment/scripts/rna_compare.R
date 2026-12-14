#!/usr/bin/env Rscript
# rna_compare: Multi-contrast DEG comparison across 2+ DE tables: shared up/down,
# discordant regulation, pairwise Spearman/Pearson log2FC correlations, and comparison plots.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(ggplot2)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--inputs", dest = "inputs", type = "character", required = TRUE, multiple = TRUE, help = "2+ label=path or path DE table arguments."),
    list(flag = "--padj", dest = "padj", type = "double", default = 0.05, help = "Adjusted p-value cutoff."),
    list(flag = "--log2fc", dest = "log2fc", type = "double", default = 1.0, help = "|log2FC| cutoff."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Compare differentially expressed genes across multiple contrasts."
)

raw_in <- unlist(lapply(opts$inputs, split_csv_arg), use.names = FALSE)
if (length(raw_in) < 2L) fail("rna_compare requires at least 2 DE tables via --inputs.")

contrasts <- list()
paths_used <- character(0)
for (idx in seq_along(raw_in)) {
  tok <- raw_in[[idx]]
  if (grepl("=", tok, fixed = TRUE)) {
    eq <- regexpr("=", tok, fixed = TRUE)[[1L]]
    lbl <- trimws(substr(tok, 1L, eq - 1L))
    pth <- trimws(substr(tok, eq + 1L, nchar(tok)))
  } else {
    pth <- tok
    lbl <- tools::file_path_sans_ext(basename(pth))
  }
  if (lbl %in% names(contrasts)) lbl <- paste0(lbl, "_", idx)
  de <- read_de_table(pth)
  de$sig <- !is.na(de$padj) & de$padj <= opts$padj & abs(de$log2fc) >= opts$log2fc
  de$dir <- ifelse(!de$sig, "ns", ifelse(de$log2fc > 0, "up", "down"))
  contrasts[[lbl]] <- de
  paths_used <- c(paths_used, pth)
}

cnames <- names(contrasts)
all_genes <- sort(unique(unlist(lapply(contrasts, `[[`, "gene"), use.names = FALSE)))

# Build unified comparison matrix
comp_df <- data.frame(gene = all_genes, stringsAsFactors = FALSE)
per_contrast <- list()
for (nm in cnames) {
  de <- contrasts[[nm]]
  m <- match(all_genes, de$gene)
  comp_df[[paste0(nm, "_log2fc")]] <- de$log2fc[m]
  comp_df[[paste0(nm, "_padj")]] <- de$padj[m]
  comp_df[[paste0(nm, "_dir")]] <- ifelse(is.na(m), "absent", de$dir[m])
  per_contrast[[nm]] <- list(
    n_genes = as.integer(nrow(de)),
    n_up = as.integer(sum(de$dir == "up")),
    n_down = as.integer(sum(de$dir == "down")),
    n_significant = as.integer(sum(de$sig))
  )
}

dir_cols <- paste0(cnames, "_dir")
dir_mat <- as.matrix(comp_df[, dir_cols, drop = FALSE])
n_up_row <- rowSums(dir_mat == "up")
n_down_row <- rowSums(dir_mat == "down")
n_sig_row <- n_up_row + n_down_row

comp_df$n_contrasts_sig <- as.integer(n_sig_row)
comp_df$category <- ifelse(
  n_up_row == length(cnames), "shared_up_all",
  ifelse(n_down_row == length(cnames), "shared_down_all",
    ifelse(n_up_row > 0L & n_down_row > 0L, "discordant",
      ifelse(n_sig_row > 1L, "shared_partial",
        ifelse(n_sig_row == 1L, "contrast_specific", "ns")
      )
    )
  )
)

# Pairwise stats
pairwise <- list()
for (i in seq_len(length(cnames) - 1L)) {
  for (j in (i + 1L):length(cnames)) {
    c1 <- cnames[[i]]
    c2 <- cnames[[j]]
    v1 <- comp_df[[paste0(c1, "_log2fc")]]
    v2 <- comp_df[[paste0(c2, "_log2fc")]]
    ok <- is.finite(v1) & is.finite(v2)
    r_p <- if (sum(ok) >= 3L) stats::cor(v1[ok], v2[ok], method = "pearson") else NA_real_
    r_s <- if (sum(ok) >= 3L) stats::cor(v1[ok], v2[ok], method = "spearman") else NA_real_
    d1 <- comp_df[[paste0(c1, "_dir")]]
    d2 <- comp_df[[paste0(c2, "_dir")]]
    pairwise[[length(pairwise) + 1L]] <- list(
      contrast_a = c1,
      contrast_b = c2,
      n_shared_genes = as.integer(sum(ok)),
      n_shared_up = as.integer(sum(d1 == "up" & d2 == "up")),
      n_shared_down = as.integer(sum(d1 == "down" & d2 == "down")),
      n_discordant = as.integer(sum((d1 == "up" & d2 == "down") | (d1 == "down" & d2 == "up"))),
      pearson_r = if (is.na(r_p)) NULL else round(r_p, 4L),
      spearman_rho = if (is.na(r_s)) NULL else round(r_s, 4L)
    )
  }
}

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "contrast-comparison.tsv")
write_tsv_utf8(comp_df[comp_df$n_contrasts_sig > 0L, , drop = FALSE], tsv_path)

# Scatter plot of first two contrasts
fig_path <- file.path(outdir, "contrast-scatter.png")
c1 <- cnames[[1L]]
c2 <- cnames[[2L]]
sc_df <- data.frame(
  x = comp_df[[paste0(c1, "_log2fc")]],
  y = comp_df[[paste0(c2, "_log2fc")]],
  cat = comp_df$category,
  stringsAsFactors = FALSE
)
sc_df <- sc_df[is.finite(sc_df$x) & is.finite(sc_df$y), , drop = FALSE]
p_sc <- ggplot2::ggplot(sc_df, ggplot2::aes(x = x, y = y, color = cat)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8") +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#94A3B8") +
  ggplot2::geom_point(alpha = 0.7, size = 1.8) +
  ggplot2::scale_color_manual(values = c(
    shared_up_all = "#E11D48", shared_down_all = "#2563EB",
    discordant = "#F59E0B", shared_partial = "#8B5CF6",
    contrast_specific = "#10B981", ns = "#CBD5E1"
  )) +
  ggplot2::labs(
    title = sprintf("Multi-Contrast log2FC Comparison (%s vs %s)", c1, c2),
    x = paste0(c1, " log2FC"),
    y = paste0(c2, " log2FC"),
    color = "Category"
  ) + theme_phi()
save_ggplot(p_sc, fig_path, width = 7.4, height = 5.6)

params_used <- list(contrasts = cnames, padj = opts$padj, log2fc = opts$log2fc)
artifacts <- list(
  write_artifact(tsv_path, "rna_compare", "Multi-contrast DEG comparison table", inputs = paths_used, parameters = params_used, shape = dim(comp_df[comp_df$n_contrasts_sig > 0L, , drop = FALSE])),
  write_artifact(fig_path, "rna_compare", "Multi-contrast log2FC scatter plot", inputs = paths_used, parameters = params_used)
)

emit(list(
  tool = "rna_compare",
  contrasts = as.list(cnames),
  per_contrast = per_contrast,
  n_union_degs = as.integer(sum(comp_df$n_contrasts_sig > 0L)),
  n_shared_up_all = as.integer(sum(comp_df$category == "shared_up_all")),
  n_shared_down_all = as.integer(sum(comp_df$category == "shared_down_all")),
  n_discordant = as.integer(sum(comp_df$category == "discordant")),
  pairwise = pairwise,
  outputs = list(table = tsv_path, scatter_figure = fig_path),
  artifacts = artifacts
))
