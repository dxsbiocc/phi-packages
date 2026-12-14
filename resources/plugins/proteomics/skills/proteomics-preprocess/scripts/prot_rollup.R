#!/usr/bin/env Rscript
# prot_rollup.R — Peptide/precursor-to-protein rollup (rrollup, top3/Hi3, median, sum)
# with unique_only or razor shared-peptide assignment, contaminant filtering,
# and per-protein peptide count export (directly compatible with DEqMS).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE),
  list(flag = "--peptide_col", dest = "peptide_col", type = "character", default = NULL),
  list(flag = "--protein_col", dest = "protein_col", type = "character", default = NULL),
  list(flag = "--shared_peptides", dest = "shared_peptides", type = "character", default = "unique_only"),
  list(flag = "--method", dest = "method", type = "character", default = "rrollup"),
  list(flag = "--min_peptides", dest = "min_peptides", type = "integer", default = 2L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Roll up peptide/precursor intensities to log2 protein matrix + peptide counts")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$input)
cols <- colnames(df)

prot_col <- if (!is.null(opts$protein_col) && nzchar(opts$protein_col)) opts$protein_col else {
  hit <- intersect(c("Protein.Group", "Genes", "Leading razor protein", "Proteins", "Protein", "protein_id", "Gene"), cols)
  if (length(hit) > 0L) hit[[1L]] else cols[[2L]]
}
pep_col <- if (!is.null(opts$peptide_col) && nzchar(opts$peptide_col)) opts$peptide_col else {
  hit <- intersect(c("Precursor.Id", "Stripped.Sequence", "Sequence", "Peptide", "peptide_id"), cols)
  if (length(hit) > 0L) hit[[1L]] else cols[[1L]]
}
det <- detect_prot_columns(df, id_col = prot_col)
sample_cols <- setdiff(det$sample_cols, c(prot_col, pep_col))
clean_names <- sub("^LFQ intensity ", "", sub(" MaxLFQ Intensity$", "", sample_cols))

keep_clean <- !is_contaminant_row(df, prot_col)
df <- df[keep_clean, , drop = FALSE]

# Handle shared peptides (semicolon-separated protein groups)
raw_prots <- trimws(as.character(df[[prot_col]]))
is_shared <- grepl(";", raw_prots, fixed = TRUE)
if (opts$shared_peptides == "unique_only") {
  df <- df[!is_shared, , drop = FALSE]
  df$.prot <- trimws(as.character(df[[prot_col]]))
} else {
  # Razor: assign to the protein with the highest total unique peptide support
  uniq_counts <- table(raw_prots[!is_shared])
  df$.prot <- vapply(raw_prots, function(p) {
    if (!grepl(";", p, fixed = TRUE)) return(p)
    parts <- trimws(strsplit(p, ";", fixed = TRUE)[[1L]])
    cnts <- ifelse(parts %in% names(uniq_counts), as.integer(uniq_counts[parts]), 0L)
    parts[[which.max(cnts)]]
  }, character(1L), USE.NAMES = FALSE)
}

mat <- as.matrix(apply(df[, sample_cols, drop = FALSE], 2L, function(x) suppressWarnings(as.numeric(x))))
colnames(mat) <- clean_names
mat[mat <= 0] <- NA_real_
scale_inf <- infer_prot_scale(mat)
log2_mat <- if (scale_inf == "raw_intensity") log2(mat) else mat
lin_mat <- if (scale_inf == "raw_intensity") mat else 2^mat

by_prot <- split(seq_len(nrow(df)), df$.prot)
min_pep <- max(1L, as.integer(opts$min_peptides))
meth <- tolower(trimws(opts$method))

prot_ids <- character(0)
pep_counts <- integer(0)
out_rows <- list()

for (pid in names(by_prot)) {
  idx <- by_prot[[pid]]
  if (length(idx) < min_pep) next
  sub_log <- log2_mat[idx, , drop = FALSE]
  sub_lin <- lin_mat[idx, , drop = FALSE]
  if (meth == "sum") {
    agg <- log2(pmax(1e-12, colSums(sub_lin, na.rm = TRUE)))
    agg[colSums(!is.na(sub_lin)) == 0L] <- NA_real_
  } else if (meth == "median") {
    agg <- apply(sub_log, 2L, stats::median, na.rm = TRUE)
  } else if (meth == "top3") {
    # Hi3: mean of top-3 most abundant peptides per protein
    ord <- order(rowMeans(sub_log, na.rm = TRUE), decreasing = TRUE)
    top_i <- ord[seq_len(min(3L, length(ord)))]
    agg <- colMeans(sub_log[top_i, , drop = FALSE], na.rm = TRUE)
    agg[is.nan(agg)] <- NA_real_
  } else {
    # rrollup: scale each peptide to the most-complete reference peptide, then median
    ref_i <- which.max(rowSums(!is.na(sub_log)))
    ref_vec <- sub_log[ref_i, ]
    scaled <- sub_log
    for (r in seq_len(nrow(sub_log))) {
      ov <- is.finite(sub_log[r, ]) & is.finite(ref_vec)
      if (sum(ov) >= 2L) {
        shift <- stats::median(ref_vec[ov] - sub_log[r, ov], na.rm = TRUE)
        scaled[r, ] <- sub_log[r, ] + shift
      }
    }
    agg <- apply(scaled, 2L, stats::median, na.rm = TRUE)
  }
  prot_ids <- c(prot_ids, pid)
  pep_counts <- c(pep_counts, length(idx))
  out_rows[[length(out_rows) + 1L]] <- agg
}

if (length(out_rows) == 0L) fail("Zero proteins passed --min_peptides threshold.")
prot_mat <- do.call(rbind, out_rows)
rownames(prot_mat) <- prot_ids

prot_tsv <- file.path(opts$output_dir, "protein_matrix.tsv")
pep_tsv <- file.path(opts$output_dir, "peptide_counts.tsv")
write_tsv(cbind(data.frame(protein_id = prot_ids, stringsAsFactors = FALSE), round(as.data.frame(prot_mat, check.names = FALSE), 5)), prot_tsv)
write_tsv(data.frame(protein_id = prot_ids, n_peptides = pep_counts, stringsAsFactors = FALSE), pep_tsv)

# Histogram of peptides per protein
p <- ggplot2::ggplot(data.frame(n_peptides = pmin(pep_counts, 30L)), ggplot2::aes(x = n_peptides)) +
  ggplot2::geom_histogram(binwidth = 1, fill = "#1d6996", color = "white") +
  ggplot2::labs(title = paste0("Peptides per Quantified Protein (", meth, ", capped at 30)"),
                subtitle = paste0("Proteins retained: ", length(prot_ids), " (min_peptides = ", min_pep, ")"),
                x = "Number of Peptides", y = "Protein Count") +
  theme_phi(base_size = 11)
fig_path <- file.path(opts$output_dir, "rollup_peptide_hist.png")
save_ggplot(p, fig_path, width = 7.4, height = 4.8)

art1 <- write_artifact(prot_tsv, "prot_rollup", "Rolled-Up Log2 Protein Matrix", inputs = opts$input)
art2 <- write_artifact(pep_tsv, "prot_rollup", "Per-Protein Peptide Counts (DEqMS Ready)", inputs = opts$input)

emit(list(
  input = normalizePath(opts$input, mustWork = FALSE),
  method = meth,
  shared_peptides = opts$shared_peptides,
  n_proteins_quantified = length(prot_ids),
  n_samples = ncol(prot_mat),
  median_peptides_per_protein = stats::median(pep_counts),
  protein_matrix_tsv = normalizePath(prot_tsv, mustWork = FALSE),
  peptide_counts_tsv = normalizePath(pep_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art1, art2)
))
