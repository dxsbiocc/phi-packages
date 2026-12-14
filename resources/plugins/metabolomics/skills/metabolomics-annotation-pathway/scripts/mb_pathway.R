#!/usr/bin/env Rscript
# Pathway & lipid-class enrichment for metabolomics:
# - mode=ids: hypergeometric ORA against user-provided or Reactome/KEGG/HMDB mapping
# - mode=masses: mummichog-style m/z adduct expansion + seeded permutation empirical p-value
# - mode=lipid_class: headgroup class & unsaturation over-representation enrichment

suppressPackageStartupMessages({
  library(ggplot2)
})

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--input", dest = "input", type = "character", required = TRUE,
       help = "Input univariate table TSV/CSV or one-column metabolite ID list"),
  list(flag = "--mode", dest = "mode", type = "character", default = "ids",
       help = "Enrichment mode: ids (ORA), masses (mummichog permutation), or lipid_class"),
  list(flag = "--mapping", dest = "mapping", type = "character", default = NULL,
       help = "Metabolite-to-pathway mapping TSV/CSV (required for ids and masses modes)"),
  list(flag = "--compound_db", dest = "compound_db", type = "character", default = NULL,
       help = "Compound exact-mass DB TSV/CSV (required for masses mode)"),
  list(flag = "--id_col", dest = "id_col", type = "character", default = NULL,
       help = "Metabolite ID or lipid name column in input (auto-detected if omitted)"),
  list(flag = "--polarity", dest = "polarity", type = "character", default = "pos",
       help = "ESI polarity for masses mode: pos (default) or neg"),
  list(flag = "--ppm", dest = "ppm", type = "double", default = 10.0,
       help = "Mass tolerance in ppm for masses mode (default 10)"),
  list(flag = "--p_cutoff", dest = "p_cutoff", type = "double", default = 0.05,
       help = "Significance cutoff (padj if available, else pvalue) for selecting significant features (default 0.05)"),
  list(flag = "--use_raw_p", dest = "use_raw_p", type = "logical", default = FALSE,
       help = "Use raw pvalue instead of padj for selecting significant features (default false)"),
  list(flag = "--min_set_size", dest = "min_set_size", type = "integer", default = 3L,
       help = "Minimum pathway/class size in universe to test (default 3)"),
  list(flag = "--n_perm", dest = "n_perm", type = "integer", default = 200L,
       help = "Number of background permutations for masses (mummichog) mode (default 200)"),
  list(flag = "--seed", dest = "seed", type = "integer", default = 42L,
       help = "Random seed for permutation enrichment (default 42)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for pathway_enrichment.tsv and dotplot PNG")
), description = "Run metabolite pathway ORA, mummichog m/z permutation enrichment, or lipid-class enrichment")

mode <- tolower(opts$mode)
if (!(mode %in% c("ids", "masses", "lipid_class"))) {
  fail(sprintf("Unsupported --mode '%s' (use ids, masses, or lipid_class).", opts$mode))
}

in_df <- read_table_auto(opts$input)
cols <- colnames(in_df)
lc <- tolower(trimws(cols))
pick_col <- function(df_cols, cands) {
  dfc <- tolower(trimws(df_cols))
  for (c in cands) {
    idx <- which(dfc == c)
    if (length(idx) > 0L) return(df_cols[[idx[[1L]]]])
  }
  NULL
}

padj_col <- pick_col(cols, c("padj", "fdr", "qvalue", "adj.p.val"))
pval_col <- pick_col(cols, c("pvalue", "pval", "p.value", "p"))
lfc_col <- pick_col(cols, c("log2fc", "log2foldchange", "logfc"))

get_sig_mask <- function(df) {
  if (!isTRUE(opts$use_raw_p) && !is.null(padj_col)) {
    p <- suppressWarnings(as.numeric(df[[padj_col]]))
    return(!is.na(p) & p <= opts$p_cutoff)
  }
  if (!is.null(pval_col)) {
    p <- suppressWarnings(as.numeric(df[[pval_col]]))
    return(!is.na(p) & p <= opts$p_cutoff)
  }
  rep(TRUE, nrow(df))
}

run_hypergeo_ora <- function(sig_ids, universe_ids, set_list, min_size) {
  sig_u <- intersect(unique(sig_ids), universe_ids)
  N <- length(universe_ids)
  k <- length(sig_u)
  rows <- list()
  for (sname in names(set_list)) {
    members <- intersect(unique(set_list[[sname]]), universe_ids)
    M <- length(members)
    if (M < min_size) next
    hits <- intersect(sig_u, members)
    x <- length(hits)
    if (x == 0L) next
    pval <- stats::phyper(x - 1L, M, N - M, k, lower.tail = FALSE)
    expected <- (M * k) / max(1, N)
    rows[[length(rows) + 1L]] <- data.frame(
      pathway = sname,
      hits = as.integer(x),
      set_size = as.integer(M),
      universe_size = as.integer(N),
      fold_enrichment = round(x / max(1e-9, expected), 3),
      pvalue = pval,
      matched_ids = paste(hits, collapse = ";"),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) {
    return(data.frame(
      pathway = character(0), hits = integer(0), set_size = integer(0),
      universe_size = integer(0), fold_enrichment = numeric(0),
      pvalue = numeric(0), padj = numeric(0), matched_ids = character(0),
      stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  out$padj <- bh_fdr(out$pvalue)
  out <- out[order(out$padj, out$pvalue), , drop = FALSE]
  rownames(out) <- NULL
  out
}

parse_mapping_sets <- function(map_path) {
  if (is.null(map_path) || !nzchar(map_path)) fail("--mapping is required for ids and masses modes.")
  mdf <- read_table_auto(map_path)
  mc <- colnames(mdf)
  id_c <- pick_col(mc, c("metabolite_id", "compound_id", "chebi_id", "kegg_id", "hmdb_id", "id")) %||% mc[[1L]]
  pw_c <- pick_col(mc, c("pathway_name", "pathway", "pathway_id", "term", "name")) %||% mc[[2L]]
  ids <- trimws(as.character(mdf[[id_c]]))
  pws <- trimws(as.character(mdf[[pw_c]]))
  ok <- nzchar(ids) & nzchar(pws) & !is.na(ids) & !is.na(pws)
  split(ids[ok], pws[ok])
}

res_df <- NULL

if (mode == "ids") {
  sets <- parse_mapping_sets(opts$mapping)
  id_c <- opts$id_col %||% pick_col(cols, c("metabolite_id", "compound_id", "chebi_id", "kegg_id", "hmdb_id", "id", "feature_id", "name")) %||% cols[[1L]]
  all_ids <- trimws(as.character(in_df[[id_c]]))
  sig_mask <- get_sig_mask(in_df)
  sig_ids <- unique(all_ids[sig_mask & nzchar(all_ids) & !is.na(all_ids)])
  bg_ids <- unique(unlist(sets, use.names = FALSE))
  # Handle headerless 1-column ID list where fread treated the first ID as column name
  if (ncol(in_df) == 1L && trimws(cols[[1L]]) %in% bg_ids) {
    all_ids <- unique(c(trimws(cols[[1L]]), all_ids))
    sig_ids <- unique(c(trimws(cols[[1L]]), sig_ids))
  }
  if (length(unique(all_ids)) > length(sig_ids)) {
    # Intersect measured background with pathway universe if full table provided
    meas_in_bg <- intersect(unique(all_ids), bg_ids)
    if (length(meas_in_bg) >= opts$min_set_size) bg_ids <- meas_in_bg
  }
  res_df <- run_hypergeo_ora(sig_ids, bg_ids, sets, opts$min_set_size)

} else if (mode == "masses") {
  sets <- parse_mapping_sets(opts$mapping)
  if (is.null(opts$compound_db) || !nzchar(opts$compound_db)) {
    fail("--compound_db is required for --mode masses (mummichog permutation enrichment).")
  }
  mz_c <- pick_col(cols, c("mz", "mzmed", "m/z", "row m/z", "average mz"))
  if (is.null(mz_c)) fail("Input table must contain an mz column for --mode masses.")
  q_mz <- suppressWarnings(as.numeric(in_df[[mz_c]]))
  ok_m <- is.finite(q_mz) & q_mz > 0
  in_df <- in_df[ok_m, , drop = FALSE]
  q_mz <- q_mz[ok_m]
  sig_mask <- get_sig_mask(in_df)
  n_sig <- sum(sig_mask)
  if (n_sig == 0L) fail("No significant features passed --p_cutoff for mummichog enrichment.")

  cdb <- read_table_auto(opts$compound_db)
  cc <- colnames(cdb)
  db_id_c <- pick_col(cc, c("compound_id", "metabolite_id", "kegg_id", "chebi_id", "hmdb_id", "id")) %||% cc[[1L]]
  db_mass_c <- pick_col(cc, c("exact_mass", "neutral_mass", "monoisotopic_mass", "mass"))
  if (is.null(db_mass_c)) fail("compound_db must contain an exact_mass / neutral_mass column.")
  db_ids <- trimws(as.character(cdb[[db_id_c]]))
  db_mass <- suppressWarnings(as.numeric(cdb[[db_mass_c]]))
  ok_db <- is.finite(db_mass) & db_mass > 0 & nzchar(db_ids)
  db_ids <- db_ids[ok_db]; db_mass <- db_mass[ok_db]

  pol <- tolower(opts$polarity)
  adducts <- if (pol == "neg") c(-1.00727645, 34.96940126, 44.99820285) else c(1.00727645, 22.98922070, 18.03382555)

  # Map each feature index -> matched compound IDs
  all_theo_mz <- unlist(lapply(adducts, function(a) db_mass + a), use.names = FALSE)
  all_theo_id <- rep(db_ids, times = length(adducts))
  ord_t <- order(all_theo_mz)
  theo_s <- all_theo_mz[ord_t]
  id_s <- all_theo_id[ord_t]

  feat_to_cids <- vector("list", length(q_mz))
  for (i in seq_along(q_mz)) {
    tol <- q_mz[[i]] * opts$ppm * 1e-6
    lo <- findInterval(q_mz[[i]] - tol, theo_s) + 1L
    hi <- findInterval(q_mz[[i]] + tol, theo_s)
    if (lo <= hi && lo <= length(theo_s)) {
      feat_to_cids[[i]] <- unique(id_s[lo:hi])
    } else {
      feat_to_cids[[i]] <- character(0)
    }
  }

  bg_cids <- unique(unlist(feat_to_cids, use.names = FALSE))
  sig_cids <- unique(unlist(feat_to_cids[sig_mask], use.names = FALSE))

  valid_sets <- list()
  for (pw in names(sets)) {
    mem <- intersect(unique(sets[[pw]]), bg_cids)
    if (length(mem) >= opts$min_set_size) valid_sets[[pw]] <- mem
  }

  if (length(valid_sets) == 0L || length(sig_cids) == 0L) {
    res_df <- data.frame(
      pathway = character(0), hits = integer(0), set_size = integer(0),
      pvalue = numeric(0), padj = numeric(0), matched_ids = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    obs_hits <- vapply(valid_sets, function(mem) length(intersect(sig_cids, mem)), integer(1))
    set.seed(as.integer(opts$seed))
    n_perm <- max(20L, as.integer(opts$n_perm))
    ge_counts <- integer(length(valid_sets))
    n_feat <- length(q_mz)
    for (b in seq_len(n_perm)) {
      perm_idx <- sample.int(n_feat, n_sig, replace = FALSE)
      p_cids <- unique(unlist(feat_to_cids[perm_idx], use.names = FALSE))
      p_hits <- vapply(valid_sets, function(mem) length(intersect(p_cids, mem)), integer(1))
      ge_counts <- ge_counts + as.integer(p_hits >= obs_hits)
    }
    emp_p <- (ge_counts + 1.0) / (n_perm + 1.0)
    res_df <- data.frame(
      pathway = names(valid_sets),
      hits = as.integer(obs_hits),
      set_size = as.integer(vapply(valid_sets, length, integer(1))),
      pvalue = round(emp_p, 6),
      padj = round(bh_fdr(emp_p), 6),
      matched_ids = vapply(valid_sets, function(mem) paste(intersect(sig_cids, mem), collapse = ";"), character(1)),
      stringsAsFactors = FALSE
    )
    res_df <- res_df[res_df$hits > 0L, , drop = FALSE]
    res_df <- res_df[order(res_df$padj, res_df$pvalue), , drop = FALSE]
    rownames(res_df) <- NULL
  }

} else if (mode == "lipid_class") {
  name_c <- opts$id_col %||% pick_col(cols, c("name", "lipid_name", "metabolite", "compound", "feature_id")) %||% cols[[1L]]
  names_v <- trimws(as.character(in_df[[name_c]]))

  extract_lipid_class <- function(s) {
    m <- regexpr("^(LPC|LPE|LPI|LPG|LPS|LPA|PC|PE|PS|PI|PG|PA|CL|SM|HexCer|Cer|TG|TAG|DG|DAG|MG|MAG|CE|CAR|ACar|FA|FFA)(?=[^A-Za-z]|$)",
                 s, perl = TRUE, ignore.case = TRUE)
    if (m[[1L]] > 0L) {
      cls <- toupper(substr(s, m[[1L]], m[[1L]] + attr(m, "match.length") - 1L))
      if (cls == "TAG") cls <- "TG"
      if (cls == "DAG") cls <- "DG"
      if (cls == "MAG") cls <- "MG"
      if (cls == "ACAR") cls <- "CAR"
      if (cls == "FFA") cls <- "FA"
      return(cls)
    }
    NA_character_
  }

  classes <- vapply(names_v, extract_lipid_class, character(1))
  ok_l <- !is.na(classes)
  if (sum(ok_l) < opts$min_set_size) {
    fail(sprintf("Fewer than %d recognizable lipid class names found in column '%s'.", opts$min_set_size, name_c))
  }
  sub_in <- in_df[ok_l, , drop = FALSE]
  sub_cls <- classes[ok_l]
  sub_ids <- sprintf("L%05d", seq_len(nrow(sub_in)))
  sig_mask <- get_sig_mask(sub_in)
  sets <- split(sub_ids, sub_cls)
  res_df <- run_hypergeo_ora(sub_ids[sig_mask], sub_ids, sets, opts$min_set_size)
  if (nrow(res_df) > 0L && !is.null(lfc_col)) {
    lfcs <- suppressWarnings(as.numeric(sub_in[[lfc_col]]))
    res_df$median_log2fc <- vapply(res_df$pathway, function(cl) {
      round(stats::median(lfcs[sub_cls == cl & sig_mask], na.rm = TRUE), 4)
    }, numeric(1))
  }
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(opts$output_dir, "pathway_enrichment.tsv")
write_tsv_utf8(res_df, out_path)

artifacts <- list(
  enrichment_table = write_artifact(
    out_path, tool = "mb_pathway", title = sprintf("Metabolomics %s enrichment results", mode),
    inputs = c(opts$input, opts$mapping %||% "", opts$compound_db %||% ""),
    parameters = list(mode = mode, p_cutoff = opts$p_cutoff, min_set_size = opts$min_set_size),
    shape = list(rows = nrow(res_df), cols = ncol(res_df))
  )
)

# Dotplot of top enriched pathways/classes
if (nrow(res_df) > 0L) {
  top_df <- head(res_df, 20L)
  top_df$neg_log10_p <- -log10(pmax(top_df$pvalue, 1e-300))
  top_df$pathway <- factor(top_df$pathway, levels = rev(top_df$pathway))
  plot_path <- file.path(opts$output_dir, "pathway_dotplot.png")
  p <- ggplot(top_df, aes(x = neg_log10_p, y = pathway, size = hits, colour = padj)) +
    geom_point(alpha = 0.9) +
    scale_colour_gradient(low = "#cc503e", high = "#1d6996") +
    labs(
      title = sprintf("Top Enriched Pathways / Classes (%s)", mode),
      x = "-log10(p-value)", y = NULL, size = "Hits", colour = "BH FDR"
    ) +
    theme_phi(base_size = 10)
  save_ggplot(p, plot_path, width = 8.0, height = max(4.2, min(10.0, 0.35 * nrow(top_df) + 2.0)))
  artifacts$dotplot <- write_artifact(plot_path, tool = "mb_pathway", title = "Pathway enrichment dotplot", inputs = opts$input)
}

emit(list(
  tool = "mb_pathway",
  mode = mode,
  n_tested = nrow(res_df),
  n_significant_fdr = as.integer(sum(!is.na(res_df$padj) & res_df$padj <= 0.05)),
  artifacts = artifacts
))
