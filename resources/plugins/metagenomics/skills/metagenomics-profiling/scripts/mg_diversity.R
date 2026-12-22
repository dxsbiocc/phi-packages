#!/usr/bin/env Rscript
# mg_diversity.R — Alpha diversity (vegan/phyloseq), rarefaction check (counts only),
# Beta diversity (Bray-Curtis / Jaccard / Aitchison CLR), PCoA/NMDS,
# vegan::adonis2 PERMANOVA (+ marginal covariates), and vegan::betadisper PERMDISP.

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Grouping column in metadata for alpha tests, PERMANOVA & PERMDISP"),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL,
       help = "Optional comma-separated covariates for marginal vegan::adonis2(by='margin')"),
  list(flag = "--values", dest = "values", type = "character", default = "auto",
       help = "Input value kind: auto|counts|relative"),
  list(flag = "--beta_metric", dest = "beta_metric", type = "character", default = "bray",
       help = "Beta diversity distance: bray|jaccard|aitchison"),
  list(flag = "--ordination", dest = "ordination", type = "character", default = "pcoa",
       help = "Ordination method: pcoa|nmds"),
  list(flag = "--permutations", dest = "permutations", type = "integer", default = 999L,
       help = "Permutation count for adonis2 & betadisper (default 999)"),
  list(flag = "--run_rarefaction", dest = "run_rarefaction", type = "logical", default = FALSE,
       help = "Generate rarefaction curves (counts only; diagnostic, does not rarefy output)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/diversity",
       help = "Output directory")
), description = "Alpha/beta diversity, PCoA/NMDS, PERMANOVA (adonis2), PERMDISP (betadisper), and rarefaction QC.")

if (is.null(opts$input)) fail("--input is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- if (!is.null(opts$metadata) && nzchar(opts$metadata)) load_metadata(opts$metadata, opts$sample_col) else NULL
if (!is.null(meta)) {
  shared_s <- intersect(colnames(mat), rownames(meta))
  if (length(shared_s) < 3L) fail("Fewer than 3 shared samples between abundance matrix and metadata.")
  mat <- mat[, shared_s, drop = FALSE]
  meta <- meta[shared_s, , drop = FALSE]
}

vkind <- if (tolower(opts$values) == "auto") infer_value_kind(mat) else tolower(opts$values)
is_counts <- vkind == "counts"
mat_rel <- to_relative(mat)
comm_t <- t(mat_rel) # samples x taxa

# 1. Alpha diversity
shannon <- vegan::diversity(comm_t, index = "shannon")
simpson <- vegan::diversity(comm_t, index = "simpson")
richness_obs <- colSums(mat > 0)
pielou <- ifelse(richness_obs > 1, shannon / log(richness_obs), NA_real_)
chao1 <- if (is_counts) {
  est <- vegan::estimateR(t(round(pmax(mat, 0))))
  as.numeric(est["S.chao1", ])
} else {
  rep(NA_real_, ncol(mat))
}

alpha_df <- data.frame(
  sample = colnames(mat),
  Observed = if (is_counts) as.integer(richness_obs) else NA_integer_,
  Chao1 = round(chao1, 3),
  Shannon = round(as.numeric(shannon), 4),
  Simpson = round(as.numeric(simpson), 4),
  Pielou = round(as.numeric(pielou), 4),
  stringsAsFactors = FALSE
)
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  alpha_df[[opts$group_col]] <- meta[alpha_df$sample, opts$group_col]
}

alpha_tsv <- file.path(opts$output_dir, "alpha_diversity.tsv")
data.table::fwrite(alpha_df, alpha_tsv, sep = "\t")

# Alpha group tests (Wilcoxon for 2 groups, Kruskal-Wallis for >2 groups)
alpha_tests <- list()
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  grp <- factor(meta[alpha_df$sample, opts$group_col])
  if (nlevels(grp) >= 2L) {
    metrics_to_test <- c("Shannon", "Simpson", if (is_counts) c("Observed", "Chao1") else character(0))
    for (mk in metrics_to_test) {
      vals <- alpha_df[[mk]]
      if (all(is.na(vals))) next
      if (nlevels(grp) == 2L) {
        wt <- suppressWarnings(wilcox.test(vals ~ grp))
        alpha_tests[[mk]] <- list(test = "wilcoxon", pvalue = signif(wt$p.value, 4))
      } else {
        kw <- kruskal.test(vals ~ grp)
        alpha_tests[[mk]] <- list(test = "kruskal_wallis", pvalue = signif(kw$p.value, 4))
      }
    }
  }
}

# 2. Beta diversity distance
b_metric <- tolower(opts$beta_metric)
if (b_metric == "aitchison") {
  clr_m <- t(clr_transform(mat))
  dmat <- dist(clr_m, method = "euclidean")
} else if (b_metric == "jaccard") {
  dmat <- vegan::vegdist(comm_t, method = "jaccard", binary = TRUE)
} else {
  dmat <- vegan::vegdist(comm_t, method = "bray")
}

dmat_m <- as.matrix(dmat)
beta_tsv <- file.path(opts$output_dir, paste0("beta_", b_metric, "_distance.tsv"))
data.table::fwrite(cbind(data.frame(sample = rownames(dmat_m), stringsAsFactors = FALSE), as.data.frame(dmat_m)),
                   beta_tsv, sep = "\t")

# 3. Ordination (PCoA or NMDS)
set.seed(42L)
if (tolower(opts$ordination) == "nmds") {
  ord_obj <- suppressWarnings(vegan::metaMDS(dmat, k = 2L, trymax = 20L, trace = 0))
  coords <- as.data.frame(ord_obj$points)
  colnames(coords) <- c("Axis1", "Axis2")
  ax_labels <- c(sprintf("NMDS1 (stress=%.3f)", ord_obj$stress), "NMDS2")
} else {
  pcoa <- cmdscale(dmat, k = 2L, eig = TRUE)
  eig_pos <- pmax(pcoa$eig, 0)
  pct <- 100 * eig_pos[1:2] / sum(eig_pos)
  coords <- as.data.frame(pcoa$points)
  colnames(coords) <- c("Axis1", "Axis2")
  ax_labels <- c(sprintf("PCoA1 (%.1f%%)", pct[[1L]]), sprintf("PCoA2 (%.1f%%)", pct[[2L]]))
}
coords$sample <- rownames(dmat_m)
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  coords$Group <- factor(meta[coords$sample, opts$group_col])
}

# 4. PERMANOVA (vegan::adonis2) & PERMDISP (vegan::betadisper)
permanova_res <- NULL
permdisp_res <- NULL
if (!is.null(meta) && !is.null(opts$group_col) && opts$group_col %in% colnames(meta)) {
  grp <- factor(meta[coords$sample, opts$group_col])
  if (nlevels(grp) >= 2L) {
    covs <- intersect(split_csv_arg(opts$covariates), colnames(meta))
    rhs <- paste(c(opts$group_col, setdiff(covs, opts$group_col)), collapse = " + ")
    fml <- as.formula(paste0("dmat ~ ", rhs))
    set.seed(42L)
    ad <- vegan::adonis2(fml, data = meta[coords$sample, , drop = FALSE],
                         permutations = as.integer(opts$permutations), by = "margin")
    ad_df <- as.data.frame(ad)
    ad_df$term <- rownames(ad_df)
    ad_tsv <- file.path(opts$output_dir, "permanova_adonis2.tsv")
    data.table::fwrite(ad_df, ad_tsv, sep = "\t")

    g_row <- ad_df[ad_df$term == opts$group_col, , drop = FALSE]
    permanova_res <- list(
      formula = deparse(fml),
      group_R2 = round(g_row$R2[[1L]], 4),
      group_F = round(g_row$F[[1L]], 4),
      group_pvalue = signif(g_row$`Pr(>F)`[[1L]], 4)
    )

    bd <- vegan::betadisper(dmat, grp)
    bd_perm <- vegan::permutest(bd, permutations = as.integer(opts$permutations))
    permdisp_res <- list(
      F = round(bd_perm$tab$F[[1L]], 4),
      pvalue = signif(bd_perm$tab$`Pr(>F)`[[1L]], 4)
    )
  }
}

# 5. Publication Figure: Alpha Shannon boxplot + Beta Ordination
if ("Group" %in% colnames(coords)) {
  p_alpha <- ggplot(alpha_df, aes(x = .data[[opts$group_col]], y = Shannon, fill = .data[[opts$group_col]])) +
    geom_boxplot(alpha = 0.75, outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.15, size = 2.0, alpha = 0.85) +
    scale_fill_manual(values = PHI_PALETTE) +
    labs(
      title = "Alpha Diversity (Shannon)",
      subtitle = if (!is.null(alpha_tests$Shannon)) sprintf("%s p = %.3g", alpha_tests$Shannon$test, alpha_tests$Shannon$pvalue) else NULL,
      x = NULL, y = "Shannon Index"
    ) +
    theme_phi() +
    theme(legend.position = "none")

  p_beta <- ggplot(coords, aes(x = Axis1, y = Axis2, color = Group)) +
    geom_point(size = 2.8, alpha = 0.9) +
    stat_ellipse(level = 0.68, linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = PHI_PALETTE) +
    labs(
      title = sprintf("Beta Diversity (%s, %s)", toupper(opts$ordination), b_metric),
      subtitle = if (!is.null(permanova_res)) sprintf("PERMANOVA R2=%.3f (p=%.3g) | PERMDISP p=%.3g",
                                                      permanova_res$group_R2, permanova_res$group_pvalue, permdisp_res$pvalue) else NULL,
      x = ax_labels[[1L]], y = ax_labels[[2L]], color = opts$group_col
    ) +
    theme_phi()
} else {
  p_alpha <- ggplot(alpha_df, aes(x = "Cohort", y = Shannon)) +
    geom_boxplot(fill = "#1B4F72", alpha = 0.7, width = 0.4) +
    geom_jitter(width = 0.1, size = 2.0) +
    labs(title = "Alpha Diversity (Shannon)", x = NULL, y = "Shannon Index") +
    theme_phi()
  p_beta <- ggplot(coords, aes(x = Axis1, y = Axis2)) +
    geom_point(size = 2.8, color = "#1B4F72", alpha = 0.9) +
    labs(title = sprintf("Beta Diversity (%s, %s)", toupper(opts$ordination), b_metric),
         x = ax_labels[[1L]], y = ax_labels[[2L]]) +
    theme_phi()
}

p_comb <- p_alpha + p_beta + plot_layout(widths = c(1, 1.45))
div_png <- file.path(opts$output_dir, "diversity_summary.png")
save_png(p_comb, div_png, width = 12, height = 5.2)

artifacts <- list(
  alpha_tsv = write_artifact(alpha_tsv, tool = "mg_diversity.R", title = "Alpha Diversity Table", inputs = opts$input),
  beta_distance_tsv = write_artifact(beta_tsv, tool = "mg_diversity.R", title = paste0("Beta Diversity Matrix (", b_metric, ")"), inputs = opts$input),
  diversity_png = write_artifact(div_png, tool = "mg_diversity.R", title = "Alpha & Beta Diversity Summary Plot", inputs = opts$input)
)

# Optional rarefaction diagnostic plot (counts only)
if (isTRUE(opts$run_rarefaction) && is_counts) {
  rare_png <- file.path(opts$output_dir, "rarefaction_curves.png")
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(rare_png, width = 8, height = 5.5, units = "in", res = 300)
  else png(rare_png, width = 8, height = 5.5, units = "in", res = 300)
  step_sz <- max(100L, floor(min(colSums(round(pmax(mat, 0)))) / 20L))
  vegan::rarecurve(t(round(pmax(mat, 0))), step = step_sz, label = ncol(mat) <= 25L,
                   col = PHI_PALETTE, main = "Sequencing Depth Rarefaction Curves (Diagnostic Only)")
  invisible(dev.off())
  artifacts$rarefaction_png <- write_artifact(rare_png, tool = "mg_diversity.R",
                                              title = "Rarefaction Curves (Depth Diagnostic)", inputs = opts$input)
}

emit(list(
  tool = "mg_diversity.R",
  value_kind = vkind,
  n_samples = ncol(mat),
  n_taxa = nrow(mat),
  beta_metric = b_metric,
  alpha_tests = alpha_tests,
  permanova = permanova_res,
  permdisp = permdisp_res,
  artifacts = artifacts
))
