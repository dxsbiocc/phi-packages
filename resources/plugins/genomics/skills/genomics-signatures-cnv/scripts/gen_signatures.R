#!/usr/bin/env Rscript
# gen_signatures.R — Extract 96-channel SBS trinucleotide mutational catalog from MAF
# (using Context column OR directly from --ref_fasta via Rsamtools::FaFile) and refit
# per-sample COSMIC exposures via MutationalPatterns::fit_to_signatures (or nnls::nnls)
# with cosine similarity reconstruction diagnostics.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("nnls")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--maf", dest = "maf", type = "character", required = TRUE),
  list(flag = "--context_col", dest = "context_col", type = "character", default = NULL),
  list(flag = "--ref_fasta", dest = "ref_fasta", type = "character", default = NULL),
  list(flag = "--ref_signatures", dest = "ref_signatures", type = "character", default = NULL),
  list(flag = "--min_snvs", dest = "min_snvs", type = "integer", default = 20L),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "SBS96 mutational catalog extraction and COSMIC signature refitting")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_table(opts$maf)
snvs <- df[df$Variant_Type == "SNP" & nchar(as.character(df$Reference_Allele)) == 1L & nchar(as.character(df$Tumor_Seq_Allele2)) == 1L, , drop = FALSE]
if (nrow(snvs) == 0L) fail("No SNV records found in MAF.")

# Locate or extract 3-mer context
lc <- tolower(colnames(snvs))
ctx_col <- if (!is.null(opts$context_col) && opts$context_col %in% colnames(snvs)) opts$context_col else {
  hit <- which(lc %in% c("context", "triplet", "trinucleotide_context", "ref_context"))
  if (length(hit) > 0L) colnames(snvs)[[hit[[1L]]]] else NULL
}

ctx_vec <- if (!is.null(ctx_col)) toupper(trimws(as.character(snvs[[ctx_col]]))) else rep(NA_character_, nrow(snvs))
if (all(is.na(ctx_vec) | !nzchar(ctx_vec)) && !is.null(opts$ref_fasta) && file.exists(opts$ref_fasta)) {
  require_pkg("Rsamtools")
  require_pkg("GenomicRanges")
  fa <- Rsamtools::FaFile(opts$ref_fasta)
  if (!file.exists(paste0(opts$ref_fasta, ".fai"))) Rsamtools::indexFa(opts$ref_fasta)
  gr <- GenomicRanges::GRanges(seqnames = as.character(snvs$Chromosome),
                               ranges = IRanges::IRanges(start = as.integer(snvs$Start_Position) - 1L, end = as.integer(snvs$Start_Position) + 1L))
  ctx_vec <- toupper(as.character(Rsamtools::getSeq(fa, gr)))
}

# Canonicalize to 96 pyrimidine channels: e.g. A[C>T]G
comp_base <- c(A = "T", T = "A", C = "G", G = "C")
bases <- c("A", "C", "G", "T")
subs6 <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
all96 <- unlist(lapply(subs6, function(s) as.vector(outer(bases, bases, function(l, r) paste0(l, "[", s, "]", r)))))

to_sbs96 <- function(ref, alt, tri) {
  if (is.na(tri) || nchar(tri) < 3L) return(NA_character_)
  mid <- floor(nchar(tri) / 2) + 1L
  l <- substr(tri, mid - 1L, mid - 1L)
  r <- substr(tri, mid + 1L, mid + 1L)
  if (!(l %in% bases && r %in% bases && ref %in% bases && alt %in% bases && ref != alt)) return(NA_character_)
  if (ref %in% c("C", "T")) {
    paste0(l, "[", ref, ">", alt, "]", r)
  } else {
    paste0(comp_base[[r]], "[", comp_base[[ref]], ">", comp_base[[alt]], "]", comp_base[[l]])
  }
}

snvs$.chan96 <- mapply(to_sbs96, toupper(snvs$Reference_Allele), toupper(snvs$Tumor_Seq_Allele2), ctx_vec, USE.NAMES = FALSE)
valid_snvs <- snvs[!is.na(snvs$.chan96), , drop = FALSE]
if (nrow(valid_snvs) == 0L) {
  fail("No valid 3-mer trinucleotide Context available. Supply a MAF with Context column or pass --ref_fasta.")
}

samples <- sort(unique(as.character(valid_snvs$Tumor_Sample_Barcode)))
cat_mat <- matrix(0L, nrow = 96L, ncol = length(samples), dimnames = list(all96, samples))
for (s in samples) {
  tab <- table(valid_snvs$.chan96[valid_snvs$Tumor_Sample_Barcode == s])
  cat_mat[names(tab), s] <- as.integer(tab)
}
cat_tsv <- file.path(opts$output_dir, "sbs96_catalog.tsv")
write_tsv(cbind(data.frame(Type = all96, stringsAsFactors = FALSE), as.data.frame(cat_mat, check.names = FALSE)), cat_tsv)

exp_tsv <- NULL
cos_tsv <- NULL
figures <- character(0)

if (!is.null(opts$ref_signatures) && nzchar(opts$ref_signatures) && file.exists(opts$ref_signatures)) {
  ref_df <- read_table(opts$ref_signatures)
  ref_mat <- as.matrix(apply(ref_df[, -1L, drop = FALSE], 2L, as.numeric))
  rownames(ref_mat) <- as.character(ref_df[[1L]])
  ref_mat <- ref_mat[all96, , drop = FALSE]

  elig <- colnames(cat_mat)[colSums(cat_mat) >= opts$min_snvs]
  if (length(elig) > 0L) {
    sub_cat <- cat_mat[, elig, drop = FALSE]
    if (requireNamespace("MutationalPatterns", quietly = TRUE)) {
      fit_mp <- MutationalPatterns::fit_to_signatures(sub_cat, ref_mat)
      contrib <- fit_mp$contribution
      reconst <- fit_mp$reconstructed
    } else {
      contrib <- sapply(elig, function(s) nnls::nnls(ref_mat, sub_cat[, s])$x)
      rownames(contrib) <- colnames(ref_mat); colnames(contrib) <- elig
      reconst <- ref_mat %*% contrib
    }
    rel_contrib <- sweep(contrib, 2L, pmax(1e-9, colSums(contrib)), "/")
    cos_sim <- vapply(elig, function(s) {
      a <- sub_cat[, s]; b <- reconst[, s]
      na <- sqrt(sum(a^2)); nb <- sqrt(sum(b^2))
      if (na == 0 || nb == 0) 0 else sum(a * b) / (na * nb)
    }, numeric(1L))

    exp_tsv <- file.path(opts$output_dir, "signature_exposures.tsv")
    cos_tsv <- file.path(opts$output_dir, "signature_cosine_diagnostics.tsv")
    write_tsv(cbind(data.frame(Signature = rownames(rel_contrib), stringsAsFactors = FALSE), round(as.data.frame(rel_contrib, check.names = FALSE), 4)), exp_tsv)
    write_tsv(data.frame(sample = elig, n_snvs = colSums(sub_cat), cosine_similarity = round(cos_sim, 4), stringsAsFactors = FALSE), cos_tsv)

    # Stacked barplot of top active signatures
    top_sigs <- rownames(rel_contrib)[order(rowMeans(rel_contrib), decreasing = TRUE)[seq_len(min(8L, nrow(rel_contrib)))]]
    plot_mat <- rel_contrib[top_sigs, , drop = FALSE]
    plot_df <- data.frame(
      sample = rep(colnames(plot_mat), each = nrow(plot_mat)),
      signature = rep(rownames(plot_mat), times = ncol(plot_mat)),
      contribution = as.numeric(plot_mat),
      stringsAsFactors = FALSE
    )
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = sample, y = contribution, fill = signature)) +
      ggplot2::geom_col(width = 0.78) +
      ggplot2::scale_fill_manual(values = phi_palette(length(top_sigs))) +
      ggplot2::labs(title = "COSMIC SBS96 Signature Exposures (MutationalPatterns)", x = NULL, y = "Relative Contribution", fill = "Signature") +
      theme_phi(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    fig_path <- file.path(opts$output_dir, "signature_exposures.png")
    save_ggplot(p, fig_path, width = max(7.5, 0.35 * length(elig) + 3.0), height = 5.4)
    figures <- c(figures, fig_path)
  }
}

art <- write_artifact(cat_tsv, "gen_signatures", "SBS96 Mutational Catalog", inputs = opts$maf)

emit(list(
  maf = normalizePath(opts$maf, mustWork = FALSE),
  n_samples = ncol(cat_mat),
  n_snvs_cataloged = sum(cat_mat),
  catalog_tsv = normalizePath(cat_tsv, mustWork = FALSE),
  exposures_tsv = if (!is.null(exp_tsv)) normalizePath(exp_tsv, mustWork = FALSE) else NULL,
  cosine_tsv = if (!is.null(cos_tsv)) normalizePath(cos_tsv, mustWork = FALSE) else NULL,
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = list(art)
))
