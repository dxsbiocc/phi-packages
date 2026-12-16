#!/usr/bin/env Rscript
# mo_pathway_integration.R — Cross-omics joint pathway enrichment via per-modality fgseaMultilevel
# + Stouffer/Fisher directional meta-analysis across 2+ ranked gene/protein/methylation DE tables.

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--de_tables", dest = "de_tables", type = "character", default = NULL,
       help = "Comma-separated named DE tables: rna=rna_de.tsv,protein=prot_de.tsv[,methylation=dmr_genes.tsv]"),
  list(flag = "--species", dest = "species", type = "character", default = "Homo sapiens",
       help = "Species for msigdbr (default 'Homo sapiens')"),
  list(flag = "--category", dest = "category", type = "character", default = "H",
       help = "MSigDB collection category (e.g. H, C2, C5; default H = Hallmark)"),
  list(flag = "--subcategory", dest = "subcategory", type = "character", default = NULL,
       help = "Optional MSigDB subcategory (e.g. CP:REACTOME, CP:KEGG_LEGACY, GO:BP)"),
  list(flag = "--gmt", dest = "gmt", type = "character", default = NULL,
       help = "Optional custom GMT file (overrides msigdbr)"),
  list(flag = "--meta_method", dest = "meta_method", type = "character", default = "stouffer",
       help = "Cross-omics p-value combination method: stouffer (directional) or fisher (omnibus)"),
  list(flag = "--top_pathways", dest = "top_pathways", type = "integer", default = 25L,
       help = "Number of top meta-enriched pathways to plot (default 25)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/pathway_integration",
       help = "Output directory")
), description = "Multi-omics joint pathway enrichment (per-modality fgseaMultilevel + Stouffer/Fisher meta-analysis).")

if (is.null(opts$de_tables) || !nzchar(opts$de_tables)) fail("--de_tables is required (e.g. rna=rna_de.tsv,protein=prot_de.tsv).")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

de_paths <- parse_named_matrices(opts$de_tables)
mod_names <- names(de_paths)

# Load gene sets
if (!is.null(opts$gmt) && nzchar(opts$gmt)) {
  if (!file.exists(opts$gmt)) fail(paste0("GMT file not found: ", opts$gmt))
  pathways <- fgsea::gmtPathways(opts$gmt)
} else {
  msig <- if (!is.null(opts$subcategory) && nzchar(opts$subcategory)) {
    msigdbr::msigdbr(species = opts$species, category = opts$category, subcategory = opts$subcategory)
  } else {
    msigdbr::msigdbr(species = opts$species, category = opts$category)
  }
  pathways <- split(msig$gene_symbol, msig$gs_name)
}

pick_rank_vec <- function(path) {
  df <- read_table_auto(path)
  lc <- tolower(colnames(df))
  g_idx <- which(lc %in% c("gene", "gene_symbol", "symbol", "feature", "id"))
  g_col <- if (length(g_idx) > 0L) colnames(df)[[g_idx[[1L]]]] else colnames(df)[[1L]]
  stat_cands <- c("stat", "t", "t_stat", "signed_stat", "log2foldchange", "logfc", "log2fc", "delta_beta")
  s_col <- NULL
  for (sc in stat_cands) {
    hit <- which(lc == sc)
    if (length(hit) > 0L) { s_col <- colnames(df)[[hit[[1L]]]]; break }
  }
  if (is.null(s_col)) fail(paste0("Could not detect ranking statistic column in ", path))
  genes <- as.character(df[[g_col]])
  vals <- suppressWarnings(as.numeric(df[[s_col]]))
  ok <- !is.na(genes) & nzchar(genes) & is.finite(vals)
  df_ok <- data.frame(gene = genes[ok], stat = vals[ok], stringsAsFactors = FALSE)
  # Deduplicate by largest |stat|
  df_ok <- df_ok[order(abs(df_ok$stat), decreasing = TRUE), , drop = FALSE]
  df_ok <- df_ok[!duplicated(df_ok$gene), , drop = FALSE]
  setNames(df_ok$stat, df_ok$gene)
}

set.seed(42L)
fg_list <- list()
for (nm in mod_names) {
  ranks <- sort(pick_rank_vec(de_paths[[nm]]), decreasing = TRUE)
  fg <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 3L, maxSize = 500L))
  if (is.null(fg) || nrow(fg) == 0L) next
  fg_df <- data.frame(
    pathway = fg$pathway,
    modality = nm,
    NES = as.numeric(fg$NES),
    pval = pmax(as.numeric(fg$pval), 1e-300),
    padj = as.numeric(fg$padj),
    size = as.integer(fg$size),
    stringsAsFactors = FALSE
  )
  fg_list[[nm]] <- fg_df
}

long_fg <- do.call(rbind, fg_list)
all_pws <- unique(long_fg$pathway)

# Meta-analysis across modalities
meta_rows <- lapply(all_pws, function(pw) {
  sub <- long_fg[long_fg$pathway == pw & is.finite(long_fg$pval) & is.finite(long_fg$NES), , drop = FALSE]
  k <- nrow(sub)
  if (k == 0L) return(NULL)
  if (tolower(opts$meta_method) == "fisher") {
    chi2 <- -2 * sum(log(sub$pval))
    meta_p <- pchisq(chi2, df = 2L * k, lower.tail = FALSE)
    meta_z <- mean(sign(sub$NES) * qnorm(pmax(sub$pval / 2, 1e-300), lower.tail = FALSE))
  } else {
    # Directional Stouffer Z combining signed two-sided p-values
    z_i <- sign(sub$NES) * qnorm(pmax(sub$pval / 2, 1e-300), lower.tail = FALSE)
    meta_z <- sum(z_i) / sqrt(k)
    meta_p <- 2 * pnorm(-abs(meta_z))
  }
  concordant <- length(unique(sign(sub$NES[sub$NES != 0]))) <= 1L && k >= 2L
  data.frame(
    pathway = pw,
    n_modalities = k,
    mean_NES = round(mean(sub$NES), 4),
    meta_z = round(meta_z, 4),
    meta_pvalue = meta_p,
    direction_concordant = concordant,
    stringsAsFactors = FALSE
  )
})
meta_df <- do.call(rbind, Filter(Negate(is.null), meta_rows))
meta_df$meta_fdr <- p.adjust(meta_df$meta_pvalue, method = "BH")
meta_df <- meta_df[order(meta_df$meta_fdr, -abs(meta_df$meta_z)), , drop = FALSE]

meta_tsv <- file.path(opts$output_dir, "multiomics_pathway_meta_enrichment.tsv")
long_tsv <- file.path(opts$output_dir, "per_modality_fgsea.tsv")
data.table::fwrite(meta_df, meta_tsv, sep = "\t")
data.table::fwrite(long_fg, long_tsv, sep = "\t")

# Cross-omics pathway NES dotplot
top_pws <- head(meta_df$pathway, as.integer(opts$top_pathways))
plot_df <- long_fg[long_fg$pathway %in% top_pws, , drop = FALSE]
plot_df$pathway_clean <- gsub("^HALLMARK_|^REACTOME_|^KEGG_|^GOBP_", "", plot_df$pathway)
pw_order <- rev(gsub("^HALLMARK_|^REACTOME_|^KEGG_|^GOBP_", "", top_pws))
plot_df$pathway_clean <- factor(plot_df$pathway_clean, levels = unique(pw_order))
plot_df$neg_log10_fdr <- pmin(-log10(pmax(plot_df$padj, 1e-10)), 10)

p_dot <- ggplot(plot_df, aes(x = modality, y = pathway_clean, color = NES, size = neg_log10_fdr)) +
  geom_point(alpha = 0.9) +
  scale_color_gradient2(low = "#1B4F72", mid = "#F7FAFC", high = "#C0392B", midpoint = 0) +
  scale_size_continuous(range = c(2, 7)) +
  labs(
    title = "Cross-Omics Integrated Pathway Enrichment",
    subtitle = sprintf("Meta-method: %s | Sig pathways (meta-FDR <= 0.05): %d",
                       opts$meta_method, sum(meta_df$meta_fdr <= 0.05, na.rm = TRUE)),
    x = "Omics Modality", y = NULL, color = "NES", size = "-log10(FDR)"
  ) +
  theme_phi(base_size = 10)

dot_png <- file.path(opts$output_dir, "multiomics_pathway_dotplot.png")
save_png(p_dot, dot_png, width = 9.5, height = max(5.5, 0.28 * length(top_pws) + 2))

artifacts <- list(
  meta_enrichment_tsv = write_artifact(meta_tsv, tool = "mo_pathway_integration.R",
                                       title = "Multi-Omics Pathway Meta-Enrichment Table",
                                       inputs = unname(unlist(de_paths))),
  per_modality_tsv = write_artifact(long_tsv, tool = "mo_pathway_integration.R",
                                    title = "Per-Modality fgsea Enrichment Table",
                                    inputs = unname(unlist(de_paths))),
  dotplot_png = write_artifact(dot_png, tool = "mo_pathway_integration.R",
                               title = "Cross-Omics Pathway NES Dotplot",
                               inputs = unname(unlist(de_paths)))
)

emit(list(
  tool = "mo_pathway_integration.R",
  meta_method = opts$meta_method,
  n_modalities = length(mod_names),
  n_pathways_tested = nrow(meta_df),
  n_sig_meta_fdr05 = as.integer(sum(meta_df$meta_fdr <= 0.05, na.rm = TRUE)),
  n_sig_concordant = as.integer(sum(meta_df$meta_fdr <= 0.05 & meta_df$direction_concordant, na.rm = TRUE)),
  top_pathways = head(meta_df$pathway, 5L),
  artifacts = artifacts
))
