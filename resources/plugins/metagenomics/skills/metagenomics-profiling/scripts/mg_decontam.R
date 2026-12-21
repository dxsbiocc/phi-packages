#!/usr/bin/env Rscript
# mg_decontam.R — Reagent/blank contaminant detection & removal using Bioconductor decontam::isContaminant().

suppressPackageStartupMessages({
  library(decontam)
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa/ASV x sample abundance matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV containing negative control flag and/or DNA concentration"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--method", dest = "method", type = "character", default = "prevalence",
       help = "decontam method: prevalence|frequency|combined|either"),
  list(flag = "--neg_col", dest = "neg_col", type = "character", default = NULL,
       help = "Metadata column identifying negative control samples (boolean or 'neg'/'blank'/'control')"),
  list(flag = "--conc_col", dest = "conc_col", type = "character", default = NULL,
       help = "Metadata column with DNA/amplicon concentration (>0) for frequency/combined mode"),
  list(flag = "--batch_col", dest = "batch_col", type = "character", default = NULL,
       help = "Optional extraction/sequencing batch column"),
  list(flag = "--threshold", dest = "threshold", type = "double", default = 0.1,
       help = "decontam p-value classification threshold (default 0.1; use 0.5 for aggressive prevalence filtering)"),
  list(flag = "--drop_neg_controls", dest = "drop_neg_controls", type = "logical", default = TRUE,
       help = "Drop negative control columns from cleaned output matrix (default true)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/decontam",
       help = "Output directory")
), description = "Identify and remove reagent/blank contaminants with Bioconductor decontam.")

if (is.null(opts$input) || is.null(opts$metadata)) fail("--input and --metadata are required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- load_metadata(opts$metadata, opts$sample_col)
shared_s <- intersect(colnames(mat), rownames(meta))
if (length(shared_s) < 4L) fail("At least 4 matched samples required for decontam.")

mat <- mat[, shared_s, drop = FALSE]
meta <- meta[shared_s, , drop = FALSE]

is_neg <- NULL
if (!is.null(opts$neg_col) && opts$neg_col %in% colnames(meta)) {
  v <- tolower(trimws(as.character(meta[[opts$neg_col]])))
  is_neg <- v %in% c("true", "1", "yes", "neg", "negative", "blank", "control", "ntc")
}
conc <- NULL
if (!is.null(opts$conc_col) && opts$conc_col %in% colnames(meta)) {
  conc <- suppressWarnings(as.numeric(meta[[opts$conc_col]]))
}
batch <- if (!is.null(opts$batch_col) && opts$batch_col %in% colnames(meta)) factor(meta[[opts$batch_col]]) else NULL

m_mode <- tolower(opts$method)
if (m_mode %in% c("prevalence", "combined", "either") && (is.null(is_neg) || !any(is_neg))) {
  fail("prevalence/combined/either mode requires --neg_col with at least one negative control sample.")
}
if (m_mode %in% c("frequency", "combined", "either") && (is.null(conc) || any(!is.finite(conc) | conc <= 0))) {
  fail("frequency/combined/either mode requires --conc_col with positive finite DNA concentrations.")
}

# decontam expects samples x taxa matrix
seqtab <- t(mat)
res <- decontam::isContaminant(
  seqtab = seqtab,
  conc = conc,
  neg = is_neg,
  method = m_mode,
  batch = batch,
  threshold = opts$threshold
)
res$taxon <- rownames(res)
res <- res[, c("taxon", setdiff(colnames(res), "taxon")), drop = FALSE]

contam_taxa <- res$taxon[isTRUE(res$contaminant) | (!is.na(res$contaminant) & res$contaminant)]
keep_taxa <- setdiff(rownames(mat), contam_taxa)
keep_samples <- if (isTRUE(opts$drop_neg_controls) && !is.null(is_neg)) shared_s[!is_neg] else shared_s

clean_mat <- mat[keep_taxa, keep_samples, drop = FALSE]

res_tsv <- file.path(opts$output_dir, "decontam_scores.tsv")
clean_tsv <- file.path(opts$output_dir, "abundance_decontaminated.tsv")
data.table::fwrite(res, res_tsv, sep = "\t")
data.table::fwrite(cbind(data.frame(taxon = rownames(clean_mat), stringsAsFactors = FALSE),
                         as.data.frame(clean_mat, check.names = FALSE)),
                   clean_tsv, sep = "\t")

# Diagnostic p-value histogram
plot_df <- res[is.finite(res$p), , drop = FALSE]
p <- ggplot(plot_df, aes(x = p, fill = contaminant)) +
  geom_histogram(bins = 30, color = "white", alpha = 0.85) +
  geom_vline(xintercept = opts$threshold, linetype = "dashed", color = "#C0392B", linewidth = 0.8) +
  scale_fill_manual(values = c(`FALSE` = "#1B4F72", `TRUE` = "#C0392B")) +
  labs(
    title = sprintf("decontam Contaminant Score Distribution (%s)", m_mode),
    subtitle = sprintf("Flagged %d / %d taxa as contaminants (threshold = %.2f)",
                       length(contam_taxa), nrow(mat), opts$threshold),
    x = "decontam Score (p)", y = "Taxa Count", fill = "Contaminant"
  ) +
  theme_phi()
png_path <- file.path(opts$output_dir, "decontam_score_distribution.png")
save_png(p, png_path, width = 7.5, height = 5)

emit(list(
  tool = "mg_decontam.R",
  method = m_mode,
  threshold = opts$threshold,
  n_samples_in = ncol(mat),
  n_neg_controls = if (!is.null(is_neg)) sum(is_neg) else 0L,
  n_taxa_in = nrow(mat),
  n_contaminants = length(contam_taxa),
  n_taxa_retained = length(keep_taxa),
  n_samples_out = ncol(clean_mat),
  artifacts = list(
    decontam_scores_tsv = write_artifact(res_tsv, tool = "mg_decontam.R", title = "decontam Contaminant Scores", inputs = c(opts$input, opts$metadata)),
    cleaned_matrix_tsv = write_artifact(clean_tsv, tool = "mg_decontam.R", title = "Decontaminated Abundance Matrix", inputs = c(opts$input, opts$metadata)),
    diagnostic_png = write_artifact(png_path, tool = "mg_decontam.R", title = "decontam Score Distribution", inputs = c(opts$input, opts$metadata))
  )
))
