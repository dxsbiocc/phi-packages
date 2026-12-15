#!/usr/bin/env Rscript
# Cis-Expression Quantitative Trait Methylation (cis-eQTM) Analysis
#
# Methodological references:
#   - Bonder MJ et al. (2017) Nat. Genet. 49(1):131-138
#     (cis-eQTM mapping linking DNA methylation to cis gene expression).
#   - Kennedy EM et al. (2018) Epigenetics 13(1):1-11
#     (covariate-adjusted cis-eQTM association modeling across human tissues).
#   - Du P et al. (2010) BMC Bioinformatics 11:587
#     (Beta-value vs logit M-value scale considerations).
#   - Benjamini Y & Hochberg Y (1995) J. R. Stat. Soc. B 57(1):289-300
#     (Benjamini-Hochberg FDR multiple testing control).

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
})

.script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(fa) == 0L) return(getwd())
  normalizePath(dirname(fa[[1L]]), winslash = "/", mustWork = FALSE)
}
.common_candidates <- c(
  file.path(.script_dir(), "..", "..", "..", "lib", "_common.R"),
  file.path(.script_dir(), "_common.R")
)
.common_path <- .common_candidates[file.exists(.common_candidates)][1L]
if (is.na(.common_path)) stop("Cannot locate methylation/lib/_common.R")
source(.common_path, local = FALSE)

opts <- parse_cli(list(
  list(flag = "--meth_matrix", dest = "meth_matrix", type = "character", required = TRUE,
       help = "CpG/probe x sample beta-value (0..1) or M-value matrix TSV/CSV."),
  list(flag = "--expr_matrix", dest = "expr_matrix", type = "character", required = TRUE,
       help = "Gene x sample normalized expression matrix TSV/CSV (e.g. log2-CPM, VST)."),
  list(flag = "--pair_map", dest = "pair_map", type = "character", default = NULL,
       help = "Optional explicit cis CpG-gene pair table (cpg_id, gene_id, optional tss_dist, region)."),
  list(flag = "--cpg_coords", dest = "cpg_coords", type = "character", default = NULL,
       help = "Optional CpG coordinate table (cpg_id, chrom, pos) when --pair_map is omitted."),
  list(flag = "--gene_coords", dest = "gene_coords", type = "character", default = NULL,
       help = "Optional gene TSS table (gene_id, chrom, tss or start/end/strand) when --pair_map is omitted."),
  list(flag = "--cis_window", dest = "cis_window", type = "integer", default = 500000L,
       help = "Maximum |pos - tss| distance in bp for coordinate-based cis pairing (default 500000)."),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV containing covariates."),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample ID column in metadata (default first column)."),
  list(flag = "--covariates", dest = "covariates", type = "character", default = NULL, multi = TRUE,
       help = "Optional confounder columns in metadata (e.g. age,sex,batch,Neutro)."),
  list(flag = "--meth_scale", dest = "meth_scale", type = "character", default = "beta",
       help = "Methylation scale for regression: beta (default) or m_value."),
  list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05,
       help = "BH FDR significance cutoff (default 0.05)."),
  list(flag = "--min_abs_r", dest = "min_abs_r", type = "double", default = 0.0,
       help = "Optional minimum |partial_r| threshold for significant cis-eQTM calls (default 0.0)."),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for eqtm_results.tsv, eqtm_summary.tsv, and meth_eqtm.png.")
), description = "Cis-eQTM analysis linking DNA methylation to cis gene expression.")

meth_scale <- tolower(trimws(opts$meth_scale))
if (!(meth_scale %in% c("beta", "m_value"))) fail("--meth_scale must be 'beta' or 'm_value'.")
if (!is.finite(opts$fdr_cutoff) || opts$fdr_cutoff <= 0 || opts$fdr_cutoff >= 1) fail("--fdr_cutoff must be in (0, 1).")
if (!is.finite(opts$min_abs_r) || opts$min_abs_r < 0 || opts$min_abs_r >= 1) fail("--min_abs_r must be in [0, 1).")
if (is.na(opts$cis_window) || opts$cis_window < 0L) fail("--cis_window must be >= 0.")

read_numeric_matrix <- function(path) {
  df <- read_table(path)
  if (ncol(df) < 2L) fail(paste0("Matrix must have ID column + >= 1 sample columns: ", path))
  ids <- make.unique(as.character(df[[1L]]))
  scols <- colnames(df)[-1L]
  num_cols <- lapply(df[, -1L, drop = FALSE], function(x) suppressWarnings(as.numeric(x)))
  mat <- matrix(unlist(num_cols, use.names = FALSE), nrow = nrow(df), ncol = length(scols),
                dimnames = list(ids, scols))
  mat
}

resolve_col_name <- function(df, candidates, required = TRUE) {
  cn <- colnames(df)
  low <- tolower(cn)
  for (cand in candidates) {
    idx <- which(low == tolower(cand))
    if (length(idx) > 0L) return(cn[idx[1L]])
  }
  if (required) fail(paste0("Could not find column matching [", paste(candidates, collapse = ", "), "] in: ", paste(cn, collapse = ", ")))
  NULL
}

# 1. Read methylation & expression matrices
meth_obj <- read_meth_matrix(opts$meth_matrix)
meth_raw <- meth_obj$mat
if (meth_obj$scale == "beta") {
  beta_mat <- meth_raw
  m_mat <- beta_to_m(meth_raw)
} else {
  m_mat <- meth_raw
  beta_mat <- m_to_beta(meth_raw)
}
meth_work <- if (meth_scale == "m_value") m_mat else beta_mat

expr_mat <- read_numeric_matrix(opts$expr_matrix)

shared_samples <- intersect(colnames(meth_work), colnames(expr_mat))
if (length(shared_samples) < 6L) {
  fail(paste0("Need at least 6 shared samples between methylation and expression matrices (found ", length(shared_samples), ")."))
}

# 2. Optional metadata & covariate design matrix
cov_cols <- opts$covariates
dropped_covs <- character(0)
Z_base <- matrix(1, nrow = length(shared_samples), ncol = 1L)
rownames(Z_base) <- shared_samples
colnames(Z_base) <- "(Intercept)"

if (!is.null(opts$metadata) && nzchar(opts$metadata) && length(cov_cols) > 0L) {
  meta <- read_table(opts$metadata)
  scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(meta)[1L]
  if (!(scol %in% colnames(meta))) fail(paste0("Sample column '", scol, "' not found in metadata."))
  meta[[scol]] <- as.character(meta[[scol]])
  shared_samples <- intersect(shared_samples, meta[[scol]])
  if (length(shared_samples) < 6L) fail("Fewer than 6 samples overlap across methylation, expression, and metadata.")
  meta_sub <- meta[match(shared_samples, meta[[scol]]), , drop = FALSE]

  missing_covs <- setdiff(cov_cols, colnames(meta_sub))
  if (length(missing_covs) > 0L) fail(paste0("Covariate column(s) not found in metadata: ", paste(missing_covs, collapse = ", ")))

  # Filter to complete cases on covariates
  cc <- rep(TRUE, nrow(meta_sub))
  cov_df <- data.frame(row.names = shared_samples)
  for (cv in cov_cols) {
    v <- meta_sub[[cv]]
    num_v <- suppressWarnings(as.numeric(v))
    if (sum(!is.na(num_v)) == sum(!is.na(v) & nzchar(trimws(as.character(v))))) {
      cc <- cc & is.finite(num_v)
      cov_df[[cv]] <- num_v
    } else {
      ch <- trimws(as.character(v))
      cc <- cc & !is.na(ch) & nzchar(ch)
      cov_df[[cv]] <- factor(ch)
    }
  }
  shared_samples <- shared_samples[cc]
  cov_df <- cov_df[cc, , drop = FALSE]
  if (length(shared_samples) < 6L) fail("Fewer than 6 complete-case samples remain after covariate NA filtering.")

  # Drop zero-variance / single-level covariates cleanly
  keep_covs <- character(0)
  for (cv in cov_cols) {
    v <- cov_df[[cv]]
    if (is.factor(v)) {
      v <- droplevels(v)
      cov_df[[cv]] <- v
      if (nlevels(v) >= 2L) keep_covs <- c(keep_covs, cv) else dropped_covs <- c(dropped_covs, cv)
    } else {
      if (stats::sd(v) > 1e-12) keep_covs <- c(keep_covs, cv) else dropped_covs <- c(dropped_covs, cv)
    }
  }
  if (length(keep_covs) > 0L) {
    form <- stats::as.formula(paste0("~ ", paste(paste0("`", keep_covs, "`"), collapse = " + ")))
    Z_full <- stats::model.matrix(form, data = cov_df)
    # QR rank pruning for collinearity
    qr_z <- qr(Z_full)
    rk <- qr_z$rank
    if (rk < ncol(Z_full)) {
      kept_idx <- qr_z$pivot[seq_len(rk)]
      dropped_idx <- setdiff(seq_len(ncol(Z_full)), kept_idx)
      dropped_covs <- unique(c(dropped_covs, colnames(Z_full)[dropped_idx]))
      Z_base <- Z_full[, sort(kept_idx), drop = FALSE]
    } else {
      Z_base <- Z_full
    }
  } else {
    Z_base <- matrix(1, nrow = length(shared_samples), ncol = 1L)
    colnames(Z_base) <- "(Intercept)"
  }
  rownames(Z_base) <- shared_samples
}

meth_work <- meth_work[, shared_samples, drop = FALSE]
beta_sub <- beta_mat[, shared_samples, drop = FALSE]
expr_sub <- expr_mat[, shared_samples, drop = FALSE]
n_samp <- length(shared_samples)
p_cov <- ncol(Z_base)
if (n_samp - p_cov - 1L < 3L) {
  fail(paste0("Insufficient residual degrees of freedom: n=", n_samp, ", covariates+intercept=", p_cov, " (need df >= 3)."))
}

# 3. Build cis CpG-gene pair table
pair_mode <- "explicit"
if (!is.null(opts$pair_map) && nzchar(opts$pair_map)) {
  pm <- read_table(opts$pair_map)
  cpg_col <- resolve_col_name(pm, c("cpg_id", "cpg", "probe_id", "probe", "site"))
  gene_col <- resolve_col_name(pm, c("gene_id", "gene", "gene_symbol", "symbol"))
  dist_col <- resolve_col_name(pm, c("tss_dist", "distance", "dist_to_tss", "dist"), required = FALSE)
  reg_col <- resolve_col_name(pm, c("region", "annotation", "feature_region"), required = FALSE)

  pairs_df <- data.frame(
    cpg_id = as.character(pm[[cpg_col]]),
    gene_id = as.character(pm[[gene_col]]),
    tss_dist = if (!is.null(dist_col)) suppressWarnings(as.numeric(pm[[dist_col]])) else NA_real_,
    region = if (!is.null(reg_col)) as.character(pm[[reg_col]]) else NA_character_,
    stringsAsFactors = FALSE
  )
} else if (!is.null(opts$gene_coords) && nzchar(opts$gene_coords)) {
  pair_mode <- "coordinate_window"
  gc_df <- read_table(opts$gene_coords)
  g_id_col <- resolve_col_name(gc_df, c("gene_id", "gene", "gene_symbol", "symbol"))
  g_chr_col <- resolve_col_name(gc_df, c("chrom", "chr", "chromosome", "seqnames"))
  g_tss_col <- resolve_col_name(gc_df, c("tss"), required = FALSE)
  if (!is.null(g_tss_col)) {
    g_tss <- suppressWarnings(as.numeric(gc_df[[g_tss_col]]))
  } else {
    g_start_col <- resolve_col_name(gc_df, c("start", "txStart", "pos"))
    g_end_col <- resolve_col_name(gc_df, c("end", "txEnd"), required = FALSE)
    g_strand_col <- resolve_col_name(gc_df, c("strand"), required = FALSE)
    st <- suppressWarnings(as.numeric(gc_df[[g_start_col]]))
    en <- if (!is.null(g_end_col)) suppressWarnings(as.numeric(gc_df[[g_end_col]])) else st
    strd <- if (!is.null(g_strand_col)) as.character(gc_df[[g_strand_col]]) else rep("+", nrow(gc_df))
    g_tss <- ifelse(strd == "-", en, st)
  }
  genes_coord <- data.frame(
    gene_id = as.character(gc_df[[g_id_col]]),
    chrom = as.character(gc_df[[g_chr_col]]),
    tss = g_tss,
    stringsAsFactors = FALSE
  )
  genes_coord <- genes_coord[genes_coord$gene_id %in% rownames(expr_sub) & is.finite(genes_coord$tss), , drop = FALSE]

  if (!is.null(opts$cpg_coords) && nzchar(opts$cpg_coords)) {
    cc_df <- read_table(opts$cpg_coords)
    c_id_col <- resolve_col_name(cc_df, c("cpg_id", "probe_id", "cpg", "probe", "id"))
    c_chr_col <- resolve_col_name(cc_df, c("chrom", "chr", "chromosome", "seqnames"))
    c_pos_col <- resolve_col_name(cc_df, c("pos", "start", "position"))
    cpgs_coord <- data.frame(
      cpg_id = as.character(cc_df[[c_id_col]]),
      chrom = as.character(cc_df[[c_chr_col]]),
      pos = suppressWarnings(as.numeric(cc_df[[c_pos_col]])),
      stringsAsFactors = FALSE
    )
  } else {
    parsed <- parse_cpg_coords(rownames(meth_work))
    if (is.null(parsed) || sum(is.finite(parsed$pos)) == 0L) {
      fail("Provide --pair_map, or provide --cpg_coords + --gene_coords (or chr:pos CpG IDs + --gene_coords).")
    }
    cpgs_coord <- data.frame(
      cpg_id = rownames(meth_work),
      chrom = as.character(parsed$chrom),
      pos = as.numeric(parsed$pos),
      stringsAsFactors = FALSE
    )
  }
  cpgs_coord <- cpgs_coord[cpgs_coord$cpg_id %in% rownames(meth_work) & is.finite(cpgs_coord$pos), , drop = FALSE]

  # Fast chromosome-wise window join with chr1 <-> 1 normalization
  norm_chrom <- function(x) {
    s <- tolower(trimws(as.character(x)))
    s <- sub("^chr", "", s)
    ifelse(s == "m", "mt", s)
  }
  cpgs_coord$chrom_key <- norm_chrom(cpgs_coord$chrom)
  genes_coord$chrom_key <- norm_chrom(genes_coord$chrom)
  genes_coord <- genes_coord[!duplicated(genes_coord$gene_id), , drop = FALSE]
  win <- as.numeric(opts$cis_window)
  pair_chunks <- list()
  common_chr <- intersect(unique(cpgs_coord$chrom_key), unique(genes_coord$chrom_key))
  for (ch in common_chr) {
    cc_ch <- cpgs_coord[cpgs_coord$chrom_key == ch, , drop = FALSE]
    gc_ch <- genes_coord[genes_coord$chrom_key == ch, , drop = FALSE]
    for (gi in seq_len(nrow(gc_ch))) {
      d <- cc_ch$pos - gc_ch$tss[gi]
      hit <- which(abs(d) <= win)
      if (length(hit) > 0L) {
        pair_chunks[[length(pair_chunks) + 1L]] <- data.frame(
          cpg_id = cc_ch$cpg_id[hit],
          gene_id = rep(gc_ch$gene_id[gi], length(hit)),
          tss_dist = d[hit],
          region = ifelse(abs(d[hit]) <= 2000, "Promoter", "Distal_Cis"),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(pair_chunks) == 0L) fail("No cis CpG-gene pairs found within --cis_window.")
  pairs_df <- do.call(rbind, pair_chunks)
} else {
  fail("Must provide either --pair_map or --gene_coords (+ optional --cpg_coords) for cis-eQTM pairing.")
}

# Deduplicate and filter to features present in both matrices
pairs_df <- pairs_df[pairs_df$cpg_id %in% rownames(meth_work) & pairs_df$gene_id %in% rownames(expr_sub), , drop = FALSE]
pairs_df <- pairs_df[!duplicated(paste(pairs_df$cpg_id, pairs_df$gene_id, sep = "\r")), , drop = FALSE]
if (nrow(pairs_df) == 0L) fail("Zero CpG-gene pairs overlap with the input methylation and expression matrices.")

# 4. Exact covariate-adjusted OLS / partial correlation across cis-pairs
Q_z <- qr.Q(qr(Z_base))
project_resid <- function(v) v - as.numeric(Q_z %*% crossprod(Q_z, v))

n_pairs <- nrow(pairs_df)
res_n <- integer(n_pairs)
res_slope <- rep(NA_real_, n_pairs)
res_se <- rep(NA_real_, n_pairs)
res_r <- rep(NA_real_, n_pairs)
res_r2 <- rep(NA_real_, n_pairs)
res_t <- rep(NA_real_, n_pairs)
res_p <- rep(NA_real_, n_pairs)
res_mean_beta <- rep(NA_real_, n_pairs)
res_sd_beta <- rep(NA_real_, n_pairs)

# Pre-residualize complete rows for speed
uniq_cpgs <- unique(pairs_df$cpg_id)
uniq_genes <- unique(pairs_df$gene_id)
cpg_complete <- apply(meth_work[uniq_cpgs, , drop = FALSE], 1L, function(x) all(is.finite(x)))
gene_complete <- apply(expr_sub[uniq_genes, , drop = FALSE], 1L, function(x) all(is.finite(x)))

cpg_resid_cache <- list()
for (cid in uniq_cpgs[cpg_complete]) {
  cpg_resid_cache[[cid]] <- project_resid(as.numeric(meth_work[cid, ]))
}
gene_resid_cache <- list()
for (gid in uniq_genes[gene_complete]) {
  gene_resid_cache[[gid]] <- project_resid(as.numeric(expr_sub[gid, ]))
}

for (i in seq_len(n_pairs)) {
  cid <- pairs_df$cpg_id[i]
  gid <- pairs_df$gene_id[i]
  bv <- as.numeric(beta_sub[cid, ])
  res_mean_beta[i] <- mean(bv[is.finite(bv)])
  res_sd_beta[i] <- stats::sd(bv[is.finite(bv)])

  if (!is.null(cpg_resid_cache[[cid]]) && !is.null(gene_resid_cache[[gid]])) {
    mx <- cpg_resid_cache[[cid]]
    gy <- gene_resid_cache[[gid]]
    df_res <- n_samp - p_cov - 1L
    res_n[i] <- n_samp
  } else {
    xv <- as.numeric(meth_work[cid, ])
    yv <- as.numeric(expr_sub[gid, ])
    ok <- is.finite(xv) & is.finite(yv)
    ni <- sum(ok)
    res_n[i] <- ni
    if (ni <= p_cov + 3L) next
    Zi <- Z_base[ok, , drop = FALSE]
    qr_i <- qr(Zi)
    rk_i <- qr_i$rank
    df_res <- ni - rk_i - 1L
    if (df_res < 3L) next
    Qi <- qr.Q(qr_i)[, seq_len(rk_i), drop = FALSE]
    mx <- xv[ok] - as.numeric(Qi %*% crossprod(Qi, xv[ok]))
    gy <- yv[ok] - as.numeric(Qi %*% crossprod(Qi, yv[ok]))
  }

  sxx <- sum(mx * mx)
  syy <- sum(gy * gy)
  if (!is.finite(sxx) || !is.finite(syy) || sxx <= 1e-12 || syy <= 1e-12) next
  sxy <- sum(mx * gy)
  slope <- sxy / sxx
  r_val <- max(-1.0, min(1.0, sxy / sqrt(sxx * syy)))
  r2_val <- r_val * r_val
  rss <- max(0.0, syy - slope * sxy)
  se_val <- sqrt((rss / df_res) / sxx)
  if (abs(r_val) >= 1.0 - 1e-12 || se_val <= 1e-15) {
    t_val <- sign(slope) * 1e6
    p_val <- 0.0
  } else {
    t_val <- slope / se_val
    p_val <- 2.0 * stats::pt(abs(t_val), df = df_res, lower.tail = FALSE)
  }

  res_slope[i] <- slope
  res_se[i] <- se_val
  res_r[i] <- r_val
  res_r2[i] <- r2_val
  res_t[i] <- t_val
  res_p[i] <- p_val
}

out_df <- data.frame(
  cpg_id = pairs_df$cpg_id,
  gene_id = pairs_df$gene_id,
  tss_dist = pairs_df$tss_dist,
  region = pairs_df$region,
  n_samples = res_n,
  mean_beta = round(res_mean_beta, 4),
  sd_beta = round(res_sd_beta, 4),
  slope = round(res_slope, 5),
  se = round(res_se, 5),
  partial_r = round(res_r, 4),
  r_squared = round(res_r2, 4),
  t_stat = round(res_t, 4),
  pvalue = res_p,
  stringsAsFactors = FALSE
)
out_df$fdr <- stats::p.adjust(out_df$pvalue, method = "BH")
out_df$significant <- is.finite(out_df$fdr) & out_df$fdr <= opts$fdr_cutoff & abs(out_df$partial_r) >= opts$min_abs_r
out_df$direction <- ifelse(
  !out_df$significant, "NS",
  ifelse(out_df$partial_r < 0, "Negative_eQTM", "Positive_eQTM")
)
out_df <- out_df[order(out_df$pvalue, -abs(out_df$partial_r), na.last = TRUE), , drop = FALSE]
rownames(out_df) <- NULL

n_tested <- sum(is.finite(out_df$pvalue))
n_sig <- sum(out_df$significant, na.rm = TRUE)
n_neg <- sum(out_df$direction == "Negative_eQTM", na.rm = TRUE)
n_pos <- sum(out_df$direction == "Positive_eQTM", na.rm = TRUE)
neg_frac <- if (n_sig > 0L) n_neg / n_sig else NA_real_
binom_p <- if (n_sig >= 5L) stats::binom.test(n_neg, n_sig, p = 0.5)$p.value else NA_real_
valid_p <- out_df$pvalue[is.finite(out_df$pvalue) & out_df$pvalue > 0]
lambda_gc <- if (length(valid_p) >= 10L) stats::median(stats::qchisq(valid_p, df = 1, lower.tail = FALSE)) / stats::qchisq(0.5, df = 1) else NA_real_

summary_df <- data.frame(
  metric = c(
    "n_samples", "n_covariates", "pair_mode", "meth_scale",
    "n_pairs_input", "n_pairs_tested", "n_sig_eqtm",
    "n_negative_eqtm", "n_positive_eqtm", "negative_fraction",
    "negative_enrichment_binom_p", "lambda_gc", "unique_sig_cpgs", "unique_sig_genes"
  ),
  value = c(
    n_samp, max(0L, p_cov - 1L), pair_mode, meth_scale,
    n_pairs, n_tested, n_sig,
    n_neg, n_pos, if (is.finite(neg_frac)) round(neg_frac, 4) else NA_character_,
    if (is.finite(binom_p)) signif(binom_p, 4) else NA_character_,
    if (is.finite(lambda_gc)) round(lambda_gc, 4) else NA_character_,
    length(unique(out_df$cpg_id[out_df$significant])),
    length(unique(out_df$gene_id[out_df$significant]))
  ),
  stringsAsFactors = FALSE
)

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
res_path <- file.path(opts$output_dir, "eqtm_results.tsv")
sum_path <- file.path(opts$output_dir, "eqtm_summary.tsv")
fig_path <- file.path(opts$output_dir, "meth_eqtm.png")

write_tsv(out_df, res_path)
write_tsv(summary_df, sum_path)

params_meta <- list(
  pair_mode = pair_mode,
  meth_scale = meth_scale,
  cis_window = opts$cis_window,
  covariates = cov_cols,
  fdr_cutoff = opts$fdr_cutoff,
  min_abs_r = opts$min_abs_r
)
write_artifact(res_path, tool = "meth_eqtm", title = "Cis-eQTM Association Results",
               inputs = c(opts$meth_matrix, opts$expr_matrix, opts$pair_map),
               parameters = params_meta, shape = dim(out_df))
write_artifact(sum_path, tool = "meth_eqtm", title = "Cis-eQTM Summary Statistics",
               inputs = c(opts$meth_matrix, opts$expr_matrix),
               parameters = params_meta, shape = dim(summary_df))

# 5. Publication-grade 2-panel diagnostic figure (Volcano + Top cis-eQTM Scatter)
plot_df <- out_df[is.finite(out_df$pvalue) & is.finite(out_df$partial_r), , drop = FALSE]
plot_df$neg_log10_p <- -log10(pmax(plot_df$pvalue, 1e-300))
plot_df$pair_label <- paste0(plot_df$cpg_id, " -> ", plot_df$gene_id)

pal <- c("Negative_eQTM" = "#1B4F72", "Positive_eQTM" = "#C0392B", "NS" = "#94A3B8")
p1 <- ggplot(plot_df, aes(x = partial_r, y = neg_log10_p, color = direction)) +
  geom_point(alpha = 0.78, size = 2.0) +
  scale_color_manual(values = pal, name = "Class") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  labs(
    title = "A. Cis-eQTM Volcano Plot",
    subtitle = paste0("Tested=", n_tested, ", Sig=", n_sig, " (Neg=", n_neg, ", Pos=", n_pos, ")"),
    x = "Covariate-Adjusted Partial Correlation (r)",
    y = expression(-log[10](italic(P)))
  ) +
  theme_phi(base_size = 10) +
  theme(legend.position = "bottom")

top_lbl <- head(plot_df[plot_df$significant, , drop = FALSE], 8L)
if (nrow(top_lbl) > 0L) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p1 <- p1 + ggrepel::geom_text_repel(
      data = top_lbl, aes(label = pair_label),
      size = 2.6, max.overlaps = 12, show.legend = FALSE, color = "#0F172A"
    )
  } else {
    p1 <- p1 + geom_text(
      data = top_lbl, aes(label = pair_label),
      size = 2.5, vjust = -0.6, show.legend = FALSE, color = "#0F172A"
    )
  }
}

# Panel B: Top cis-eQTM scatter (Frisch-Waugh-Lovell covariate-adjusted residuals when covariates > 0)
if (nrow(plot_df) > 0L) {
  top1 <- plot_df[1L, ]
  xv_raw <- as.numeric(meth_work[top1$cpg_id, ])
  yv_raw <- as.numeric(expr_sub[top1$gene_id, ])
  ok_top <- is.finite(xv_raw) & is.finite(yv_raw)
  if (p_cov > 1L && sum(ok_top) > p_cov + 2L) {
    Zt <- Z_base[ok_top, , drop = FALSE]
    Qt <- qr.Q(qr(Zt))[, seq_len(qr(Zt)$rank), drop = FALSE]
    x_plot <- (xv_raw[ok_top] - as.numeric(Qt %*% crossprod(Qt, xv_raw[ok_top]))) + mean(xv_raw[ok_top])
    y_plot <- (yv_raw[ok_top] - as.numeric(Qt %*% crossprod(Qt, yv_raw[ok_top]))) + mean(yv_raw[ok_top])
    x_lbl <- if (meth_scale == "m_value") "Covariate-Adjusted M-value" else "Covariate-Adjusted Beta-value"
    y_lbl <- paste0(top1$gene_id, " Expression (Adjusted)")
  } else {
    x_plot <- xv_raw[ok_top]
    y_plot <- yv_raw[ok_top]
    x_lbl <- if (meth_scale == "m_value") "DNA Methylation (M-value)" else "DNA Methylation (Beta-value)"
    y_lbl <- paste0(top1$gene_id, " Expression")
  }
  sc_df <- data.frame(meth = x_plot, expr = y_plot)
  col_top <- if (top1$partial_r < 0) "#1B4F72" else "#C0392B"
  p2 <- ggplot(sc_df, aes(x = meth, y = expr)) +
    geom_point(color = col_top, alpha = 0.82, size = 2.3) +
    geom_smooth(method = "lm", se = TRUE, color = "#0F172A", fill = "#CBD5E1", linewidth = 0.9) +
    labs(
      title = paste0("B. Top Pair: ", top1$cpg_id, " vs ", top1$gene_id),
      subtitle = sprintf("partial r = %.3f, FDR = %.2e, n = %d", top1$partial_r, top1$fdr, top1$n_samples),
      x = x_lbl,
      y = y_lbl
    ) +
    theme_phi(base_size = 10)
} else {
  p2 <- ggplot() + theme_void() + labs(title = "B. No Testable Cis-eQTM Pairs")
}

if (requireNamespace("patchwork", quietly = TRUE)) {
  combined <- patchwork::wrap_plots(p1, p2, ncol = 2L)
} else {
  combined <- p1
}
save_ggplot(combined, fig_path, width = 11.4, height = 5.0, dpi = 300)
write_artifact(fig_path, tool = "meth_eqtm", title = "Cis-eQTM Volcano & Top Pair Scatter Plot",
               inputs = c(opts$meth_matrix, opts$expr_matrix),
               parameters = params_meta)

top_hits <- head(out_df[, c("cpg_id", "gene_id", "partial_r", "slope", "pvalue", "fdr", "direction")], 10L)

emit(list(
  status = "ok",
  tool = "meth_eqtm",
  n_samples = n_samp,
  n_covariates_used = max(0L, p_cov - 1L),
  dropped_covariates = I(dropped_covs),
  pair_mode = pair_mode,
  meth_scale = meth_scale,
  n_pairs_tested = n_tested,
  n_sig_eqtm = n_sig,
  n_negative_eqtm = n_neg,
  n_positive_eqtm = n_pos,
  negative_fraction = if (is.finite(neg_frac)) round(neg_frac, 4) else NULL,
  lambda_gc = if (is.finite(lambda_gc)) round(lambda_gc, 4) else NULL,
  top_hits = top_hits,
  outputs = list(
    eqtm_results = res_path,
    eqtm_summary = sum_path,
    figure = fig_path
  )
))
