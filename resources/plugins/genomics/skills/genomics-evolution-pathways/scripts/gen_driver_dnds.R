#!/usr/bin/env Rscript
# gen_driver_dnds.R — Cancer Driver Gene Positive Selection Analysis via Empirical-Bayes
# Gamma-Poisson dN/dS Likelihood Ratio Test (dNdScv-style).
#
# Methodological References:
#   1. Martincorena I, Raine KM, Gerstung M, Dawson KJ, Haase K, Van Loo P,
#      Davies H, Stratton MR, Campbell PJ. "Universal Patterns of Selection in
#      Cancer and Somatic Tissues." Cell 171(5):1029-1041 (2017).
#      doi:10.1016/j.cell.2017.09.042.
#      -> Empirical-Bayes Gamma-Poisson background synonymous rate shrinkage,
#         per-class dN/dS MLEs (w_mis, w_non, w_spl), hypermutator capping, and
#         positive-selection likelihood ratio test (LRT).
#   2. Vogelstein B, Papadopoulos N, Velculescu VE, Zhou S, Diaz LA, Kinzler KW.
#      "Cancer genome landscapes." Science 339(6127):1546-1558 (2013).
#      doi:10.1126/science.1235122.
#      -> Oncogene (missense-dominant) vs Tumor Suppressor Gene (truncating-enriched)
#         driver mechanism classification.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("ggplot2")
require_pkg("ggrepel")
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

opts <- parse_cli(list(
  list(flag = "--maf", dest = "maf", type = "character", required = TRUE,
       help = "Somatic MAF/TSV with Hugo_Symbol, Tumor_Sample_Barcode, Variant_Classification"),
  list(flag = "--gene_lengths", dest = "gene_lengths", type = "character", default = NULL,
       help = "Optional TSV/CSV with gene (Hugo_Symbol) and cds_length (bp) for coding-length exposure normalization"),
  list(flag = "--max_muts_per_gene_sample", dest = "max_muts_per_gene_sample", type = "integer", default = 3L,
       help = "Cap mutations per gene per sample to prevent hypermutator/kataegis inflation (default 3; 0 disables)"),
  list(flag = "--min_muts", dest = "min_muts", type = "integer", default = 2L,
       help = "Minimum total coding mutations per gene to test (default 2)"),
  list(flag = "--fdr", dest = "fdr", type = "double", default = 0.05,
       help = "BH FDR threshold for significant positively selected driver genes (default 0.05)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for driver_dnds_results.tsv and overview PNG")
), description = "Empirical-Bayes Gamma-Poisson dN/dS positive-selection cancer driver test (dNdScv-style)")

if (!is.finite(opts$max_muts_per_gene_sample) || opts$max_muts_per_gene_sample < 0L) {
  fail("--max_muts_per_gene_sample must be >= 0.")
}
if (!is.finite(opts$min_muts) || opts$min_muts < 1L) fail("--min_muts must be >= 1.")
if (!is.finite(opts$fdr) || opts$fdr <= 0 || opts$fdr > 1) fail("--fdr must be in (0, 1].")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

maf <- read_table(opts$maf)
col_low <- setNames(colnames(maf), tolower(trimws(colnames(maf))))

pick_col <- function(cands, label) {
  for (c in cands) {
    if (c %in% names(col_low)) return(unname(col_low[[c]]))
  }
  fail(paste0("Could not find ", label, " column (tried: ", paste(cands, collapse = ", "), ")."))
}

gene_col <- pick_col(c("hugo_symbol", "gene", "symbol", "gene_name"), "gene")
samp_col <- pick_col(c("tumor_sample_barcode", "sample", "sample_id", "patient"), "sample")
vc_col <- pick_col(c("variant_classification", "consequence", "effect", "mutation_type", "class"), "Variant_Classification")

df <- data.frame(
  gene = trimws(as.character(maf[[gene_col]])),
  sample = trimws(as.character(maf[[samp_col]])),
  vc = trimws(as.character(maf[[vc_col]])),
  stringsAsFactors = FALSE
)
df <- df[!is.na(df$gene) & nzchar(df$gene) & !(tolower(df$gene) %in% c("na", "nan", "unknown", ".")), , drop = FALSE]
df <- df[!is.na(df$sample) & nzchar(df$sample), , drop = FALSE]

# Map MAF Variant_Classification / VEP consequence terms to canonical dN/dS classes
classify_vc <- function(v) {
  vl <- tolower(v)
  ifelse(
    vl %in% c("silent", "synonymous_variant", "synonymous", "syn"), "syn",
    ifelse(
      vl %in% c("missense_mutation", "missense_variant", "missense", "mis"), "mis",
      ifelse(
        vl %in% c("nonsense_mutation", "stop_gained", "nonsense", "non"), "non",
        ifelse(
          vl %in% c("splice_site", "splice_donor_variant", "splice_acceptor_variant", "essential_splice", "spl"), "spl",
          ifelse(
            grepl("frame_shift|frameshift|in_frame|indel|translation_start_site|nonstop_mutation", vl), "indel",
            "other"
          )
        )
      )
    )
  )
}
df$cls <- classify_vc(df$vc)
df <- df[df$cls %in% c("syn", "mis", "non", "spl", "indel"), , drop = FALSE]
if (nrow(df) < 10L) fail("Fewer than 10 coding mutations found in MAF after filtering.")

warnings_list <- character(0)

# Martincorena et al. (2017) hypermutator / kataegis per-gene-per-sample cap
n_before_cap <- nrow(df)
if (opts$max_muts_per_gene_sample > 0L) {
  gs_key <- paste(df$gene, df$sample, sep = "\r")
  ord_idx <- seq_len(nrow(df))
  # Keep up to max_muts_per_gene_sample rows per (gene, sample)
  keep_cap <- stats::ave(ord_idx, gs_key, FUN = seq_along) <= opts$max_muts_per_gene_sample
  df <- df[keep_cap, , drop = FALSE]
  n_capped <- n_before_cap - nrow(df)
  if (n_capped > 0L) {
    warnings_list <- c(warnings_list,
      paste0("Capped ", n_capped, " excess mutations (> ", opts$max_muts_per_gene_sample, " per gene-sample) to prevent hypermutator distortion."))
  }
}

# Aggregate mutation counts per gene
genes <- sort(unique(df$gene))
tab_cls <- table(factor(df$gene, levels = genes), factor(df$cls, levels = c("syn", "mis", "non", "spl", "indel")))
n_syn <- as.integer(tab_cls[, "syn"])
n_mis <- as.integer(tab_cls[, "mis"])
n_non <- as.integer(tab_cls[, "non"])
n_spl <- as.integer(tab_cls[, "spl"])
n_ind <- as.integer(tab_cls[, "indel"])
n_tot <- n_syn + n_mis + n_non + n_spl + n_ind
n_samples_gene <- as.integer(tapply(df$sample, factor(df$gene, levels = genes), function(x) length(unique(x))))
n_samples_gene[is.na(n_samples_gene)] <- 0L
n_cohort_samples <- length(unique(df$sample))

# Optional gene CDS length / per-class opportunity exposure vectors (relative to median)
# Standard human coding-sequence neutral substitution opportunity ratios relative to synonymous sites
# (Martincorena et al., Cell 2017): L_mis/L_syn ~= 2.65, L_non/L_syn ~= 0.14, L_spl/L_syn ~= 0.06
len_rel <- rep(1.0, length(genes))
r_mis_vec <- rep(2.65, length(genes))
r_non_vec <- rep(0.14, length(genes))
r_spl_vec <- rep(0.06, length(genes))
has_lengths <- FALSE
if (!is.null(opts$gene_lengths) && nzchar(opts$gene_lengths)) {
  gl <- read_table(opts$gene_lengths)
  gl_low <- setNames(colnames(gl), tolower(trimws(colnames(gl))))
  if (ncol(gl) >= 2L) {
    g_col_gl <- if ("gene" %in% names(gl_low)) gl_low[["gene"]] else if ("hugo_symbol" %in% names(gl_low)) gl_low[["hugo_symbol"]] else colnames(gl)[[1L]]
    g_names_gl <- trimws(as.character(gl[[g_col_gl]]))
    if (all(c("l_syn", "l_mis", "l_non", "l_spl") %in% names(gl_low))) {
      lsyn_map <- setNames(suppressWarnings(as.numeric(gl[[gl_low[["l_syn"]]]])), g_names_gl)
      lmis_map <- setNames(suppressWarnings(as.numeric(gl[[gl_low[["l_mis"]]]])), g_names_gl)
      lnon_map <- setNames(suppressWarnings(as.numeric(gl[[gl_low[["l_non"]]]])), g_names_gl)
      lspl_map <- setNames(suppressWarnings(as.numeric(gl[[gl_low[["l_spl"]]]])), g_names_gl)
      valid_ls <- is.finite(lsyn_map) & lsyn_map > 0
      med_ls <- stats::median(lsyn_map[valid_ls], na.rm = TRUE)
      if (is.finite(med_ls) && med_ls > 0) {
        m_ls <- lsyn_map[genes]
        ok <- is.finite(m_ls) & m_ls > 0
        len_rel[ok] <- m_ls[ok] / med_ls
        m_mi <- lmis_map[genes]; ok_m <- ok & is.finite(m_mi) & m_mi > 0; r_mis_vec[ok_m] <- m_mi[ok_m] / m_ls[ok_m]
        m_no <- lnon_map[genes]; ok_n <- ok & is.finite(m_no) & m_no > 0; r_non_vec[ok_n] <- m_no[ok_n] / m_ls[ok_n]
        m_sp <- lspl_map[genes]; ok_p <- ok & is.finite(m_sp) & m_sp > 0; r_spl_vec[ok_p] <- m_sp[ok_p] / m_ls[ok_p]
        has_lengths <- any(ok)
      }
    } else {
      l_col_gl <- if ("cds_len" %in% names(gl_low)) gl_low[["cds_len"]] else if ("cds_length" %in% names(gl_low)) gl_low[["cds_length"]] else if ("length" %in% names(gl_low)) gl_low[["length"]] else colnames(gl)[[2L]]
      g_map <- setNames(suppressWarnings(as.numeric(gl[[l_col_gl]])), g_names_gl)
      g_map <- g_map[is.finite(g_map) & g_map > 0]
      matched <- g_map[genes]
      med_len <- stats::median(g_map, na.rm = TRUE)
      if (is.finite(med_len) && med_len > 0) {
        len_rel <- ifelse(is.finite(matched), matched / med_len, 1.0)
        has_lengths <- TRUE
      }
    }
  }
}

# Empirical-Bayes Gamma(alpha, beta) prior on per-gene background synonymous rate lambda_syn_g = rate_g * len_rel_g
# For n_g ~ Poisson(L_g * rate_g), Var(n_g / L_g) = Var(rate_g) + mu_syn * E[1 / L_g]
syn_rate <- n_syn / len_rel
mu_syn <- mean(syn_rate)
if (!is.finite(mu_syn) || mu_syn <= 1e-6) {
  # Fallback if dataset has almost no synonymous mutations (e.g., targeted panel with silent filtered out)
  mu_syn <- max(mean((n_mis + n_non + n_spl) / ((r_mis_vec + r_non_vec + r_spl_vec) * len_rel)), 0.05)
  warnings_list <- c(warnings_list,
    "Very few synonymous mutations observed; inferred baseline rate from nonsynonymous background (results are approximate).")
}
var_syn <- stats::var(syn_rate)
pois_var_term <- mu_syn * mean(1.0 / len_rel)
excess_var <- if (is.finite(var_syn) && var_syn > pois_var_term) var_syn - pois_var_term else mu_syn * 0.25
alpha_prior <- max(min((mu_syn^2) / max(excess_var, 1e-6), 20.0), 1.05)
beta_prior <- alpha_prior / mu_syn

# Filter genes meeting min_muts for testing
test_idx <- which(n_tot >= opts$min_muts)
if (length(test_idx) == 0L) fail(paste0("No genes had >= ", opts$min_muts, " coding mutations."))

# Poisson log-likelihood helper
pois_ll <- function(k, lam) {
  lam <- pmax(lam, 1e-12)
  sum(k * log(lam) - lam - lgamma(k + 1.0))
}

# Fit per-gene Empirical-Bayes Gamma-Poisson dN/dS MAP and exact constrained positive-selection LRT
# Under H0 (neutrality, w_c = 1): exact Gamma-Poisson posterior mode
#   t0* = max((k_s + k_m + k_n + k_p + alpha - 1) / (L_g * (1 + r_m + r_n + r_p) + beta), eps)
# Under H1 (positive selection, w_c >= 1 for c in {mis, non, spl}):
#   Solve exact constrained joint MAP over all 2^3 active sets S (free w_c >= 1 vs clamped w_c = 1),
#   guaranteeing ll1* >= ll0* mathematically.
active_sets <- expand.grid(m = c(FALSE, TRUE), n = c(FALSE, TRUE), p = c(FALSE, TRUE))
rows_out <- vector("list", length(test_idx))

for (k_i in seq_along(test_idx)) {
  g <- test_idx[[k_i]]
  ks <- n_syn[[g]]; km <- n_mis[[g]]; kn <- n_non[[g]]; kp <- n_spl[[g]]; ki <- n_ind[[g]]
  lr <- len_rel[[g]]
  rm_g <- r_mis_vec[[g]]; rn_g <- r_non_vec[[g]]; rp_g <- r_spl_vec[[g]]
  r_vec <- c(rm_g, rn_g, rp_g)
  k_ns <- c(km, kn, kp)

  # Posterior mean synonymous rate under Gamma(alpha_prior, beta_prior)
  lam_syn_post <- ((ks + alpha_prior) / (lr + beta_prior)) * lr
  e_mis <- lam_syn_post * rm_g
  e_non <- lam_syn_post * rn_g
  e_spl <- lam_syn_post * rp_g
  e_ns <- e_mis + e_non + e_spl

  # Raw MLEs (with neutral rate shrinkage)
  w_mis_mle <- km / max(e_mis, 1e-9)
  w_non_mle <- kn / max(e_non, 1e-9)
  w_spl_mle <- kp / max(e_spl, 1e-9)
  w_all_mle <- (km + kn + kp) / max(e_ns, 1e-9)

  # Exact Gamma-Poisson MAP under H0 (S = empty: all w_c = 1)
  t0 <- max((ks + sum(k_ns) + alpha_prior - 1.0) / (lr * (1.0 + sum(r_vec)) + beta_prior), 1e-9)
  ll0 <- pois_ll(c(ks, k_ns), t0 * lr * c(1.0, r_vec)) +
    stats::dgamma(t0, shape = alpha_prior, rate = beta_prior, log = TRUE)

  # Exact constrained joint MAP under H1 (w_c >= 1) over all 8 active sets
  ll1 <- ll0
  for (s_i in seq_len(nrow(active_sets))) {
    act <- c(active_sets$m[[s_i]], active_sets$n[[s_i]], active_sets$p[[s_i]])
    k_clamped <- sum(k_ns[!act])
    r_clamped <- sum(r_vec[!act])
    t_cand <- max((ks + k_clamped + alpha_prior - 1.0) / (lr * (1.0 + r_clamped) + beta_prior), 1e-9)
    w_cand <- rep(1.0, 3L)
    for (j_c in which(act)) {
      w_cand[[j_c]] <- max(1.0, k_ns[[j_c]] / max(t_cand * lr * r_vec[[j_c]], 1e-9))
    }
    ll_cand <- pois_ll(c(ks, k_ns), t_cand * lr * c(1.0, r_vec * w_cand)) +
      stats::dgamma(t_cand, shape = alpha_prior, rate = beta_prior, log = TRUE)
    if (is.finite(ll_cand) && ll_cand > ll1) ll1 <- ll_cand
  }

  lrt_stat <- max(0.0, 2.0 * (ll1 - ll0))
  # 3-class positive-selection LRT p-value (chi-square df=3)
  pval_sub <- stats::pchisq(lrt_stat, df = 3, lower.tail = FALSE)

  # Truncating enrichment fraction (Vogelstein 20/20 rule)
  n_trunc <- kn + kp + ki
  trunc_frac <- n_trunc / max(km + n_trunc, 1L)

  rows_out[[k_i]] <- data.frame(
    gene = genes[[g]],
    n_samples_mut = n_samples_gene[[g]],
    sample_freq = round(n_samples_gene[[g]] / max(n_cohort_samples, 1L), 4),
    n_syn = ks,
    n_mis = km,
    n_non = kn,
    n_spl = kp,
    n_indel = ki,
    exp_syn = round(lam_syn_post, 3),
    w_mis = round(w_mis_mle, 3),
    w_non = round(w_non_mle, 3),
    w_spl = round(w_spl_mle, 3),
    w_all = round(w_all_mle, 3),
    truncating_frac = round(trunc_frac, 3),
    lrt_stat = round(lrt_stat, 4),
    pvalue = pval_sub,
    stringsAsFactors = FALSE
  )
}

res_df <- do.call(rbind, rows_out)
res_df$fdr <- stats::p.adjust(res_df$pvalue, method = "BH")
res_df$driver_class <- ifelse(
  is.finite(res_df$fdr) & res_df$fdr < opts$fdr & res_df$w_all > 1.2,
  ifelse(res_df$truncating_frac >= 0.25 | (res_df$w_non > res_df$w_mis * 1.5 & (res_df$n_non + res_df$n_spl) >= 2L),
         "TSG-like", "Oncogene-like"),
  "Neutral"
)
res_df <- res_df[order(res_df$fdr, -res_df$lrt_stat), ]
rownames(res_df) <- NULL

res_tsv <- file.path(opts$output_dir, "driver_dnds_results.tsv")
write_tsv(res_df, res_tsv)

# --- 2-panel publication-grade figure ---
pal_cls <- c("Oncogene-like" = "#cc503e", "TSG-like" = "#1d6996", "Neutral" = "#cbd5e1")
plot_df <- res_df
plot_df$log2_wall <- log2(pmax(plot_df$w_all, 0.125))
plot_df$neglog10_fdr <- -log10(pmax(plot_df$fdr, 1e-300))
plot_df$w_trunc <- pmax(plot_df$w_non, plot_df$w_spl)
plot_df$log2_wmis <- log2(pmax(plot_df$w_mis, 0.25))
plot_df$log2_wtrunc <- log2(pmax(plot_df$w_trunc, 0.25))
lbl_df <- head(plot_df[plot_df$driver_class != "Neutral", , drop = FALSE], 15L)

p_vol <- ggplot(plot_df, aes(x = log2_wall, y = neglog10_fdr, color = driver_class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_hline(yintercept = -log10(opts$fdr), linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_point(aes(size = n_samples_mut), alpha = 0.8) +
  scale_color_manual(values = pal_cls) +
  scale_size_continuous(range = c(1.6, 5.0), name = "Mutated Samples") +
  labs(
    title = "A. Positive Selection dN/dS Driver Discovery",
    subtitle = sprintf("n=%d genes tested (%d samples) | Oncogene-like=%d, TSG-like=%d (FDR<%.2g)",
                       nrow(res_df), n_cohort_samples,
                       sum(res_df$driver_class == "Oncogene-like"),
                       sum(res_df$driver_class == "TSG-like"), opts$fdr),
    x = "log2(dN/dS, w_all)",
    y = "-log10(BH FDR)",
    color = "Driver Class"
  ) +
  theme_phi(base_size = 9.5)
if (nrow(lbl_df) > 0L) {
  p_vol <- p_vol + ggrepel::geom_text_repel(data = lbl_df, aes(label = gene), size = 2.9, max.overlaps = 15, show.legend = FALSE)
}

# Panel B: Missense vs Truncating selection (Oncogene vs TSG architecture)
p_arch <- ggplot(plot_df, aes(x = log2_wmis, y = log2_wtrunc, color = driver_class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.45) +
  geom_point(alpha = 0.78, size = 2.0) +
  scale_color_manual(values = pal_cls) +
  labs(
    title = "B. Selection Mode: Missense vs Truncating dN/dS",
    subtitle = "Upper-left = TSG-like (nonsense/splice); Lower-right = Oncogene-like (missense)",
    x = "log2(w_missense)",
    y = "log2(max(w_nonsense, w_splice))",
    color = "Driver Class"
  ) +
  theme_phi(base_size = 9.5)
if (nrow(lbl_df) > 0L) {
  p_arch <- p_arch + ggrepel::geom_text_repel(data = lbl_df, aes(label = gene), size = 2.8, max.overlaps = 15, show.legend = FALSE)
}

fig_png <- file.path(opts$output_dir, "driver_dnds_overview.png")
fig_list <- list(overview = fig_png)
if (requireNamespace("patchwork", quietly = TRUE)) {
  comb_p <- patchwork::wrap_plots(p_vol, p_arch, guides = "collect")
  save_ggplot(comb_p, fig_png, width = 12.6, height = 5.6, dpi = 300)
} else {
  save_ggplot(p_vol, fig_png, width = 8.0, height = 5.6, dpi = 300)
  fig_arch <- file.path(opts$output_dir, "driver_dnds_selection_mode.png")
  save_ggplot(p_arch, fig_arch, width = 7.6, height = 5.4, dpi = 300)
  write_artifact(fig_arch, tool = "gen_driver_dnds.R", title = "Driver Selection Mode Scatter", inputs = c(opts$maf))
  fig_list$selection_mode <- fig_arch
}

write_artifact(res_tsv, tool = "gen_driver_dnds.R", title = "Cancer Driver dN/dS Results", inputs = c(opts$maf))
write_artifact(fig_png, tool = "gen_driver_dnds.R", title = "Cancer Driver dN/dS Overview", inputs = c(opts$maf))

emit(list(
  tool = "gen_driver_dnds.R",
  maf = opts$maf,
  n_samples = n_cohort_samples,
  n_coding_muts = nrow(df),
  n_genes_tested = nrow(res_df),
  used_gene_lengths = has_lengths,
  gamma_prior_alpha = round(alpha_prior, 3),
  gamma_prior_beta = round(beta_prior, 3),
  n_drivers = sum(res_df$driver_class != "Neutral"),
  n_oncogene_like = sum(res_df$driver_class == "Oncogene-like"),
  n_tsg_like = sum(res_df$driver_class == "TSG-like"),
  top_drivers = head(res_df[res_df$driver_class != "Neutral", , drop = FALSE], 15L),
  warnings = as.list(warnings_list),
  tables = list(driver_dnds = res_tsv),
  figures = fig_list
))
