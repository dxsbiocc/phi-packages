#!/usr/bin/env Rscript
# MS1 feature grouping & putative annotation (MSI Level 3):
# 13C isotopes, ESI pos/neg adduct pairs, neutral losses, pseudospectrum grouping,
# and optional exact-mass matching against a user-supplied compound database.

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
       help = "Feature table or univariate table containing mz and rt columns"),
  list(flag = "--polarity", dest = "polarity", type = "character", default = "pos",
       help = "ESI ionization polarity: pos (default) or neg"),
  list(flag = "--ppm", dest = "ppm", type = "double", default = 10.0,
       help = "Mass accuracy tolerance in ppm (default 10)"),
  list(flag = "--rt_tol", dest = "rt_tol", type = "double", default = 5.0,
       help = "Retention time grouping window in seconds (auto-converted if RT is in minutes; default 5)"),
  list(flag = "--min_corr", dest = "min_corr", type = "double", default = 0.0,
       help = "Optional minimum Pearson correlation across samples to confirm co-eluting pairs (default 0 = RT+m/z only)"),
  list(flag = "--compound_db", dest = "compound_db", type = "character", default = NULL,
       help = "Optional user-supplied compound DB TSV/CSV (columns: compound_id/name + exact_mass/neutral_mass)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for pseudospectrum annotations and optional DB matches")
), description = "Group co-eluting isotopes/adducts/neutral losses and run MSI Level 3 MS1 annotation")

pol <- tolower(opts$polarity)
if (!(pol %in% c("pos", "neg"))) fail(sprintf("Unsupported --polarity '%s' (use pos or neg).", opts$polarity))

raw_df <- read_table_auto(opts$input)
cols <- colnames(raw_df)
lc <- tolower(trimws(cols))
pick_col <- function(cands) {
  for (c in cands) {
    idx <- which(lc == c)
    if (length(idx) > 0L) return(cols[[idx[[1L]]]])
  }
  NULL
}
id_col <- pick_col(c("feature_id", "feature", "id", "row id", "alignment id")) %||% cols[[1L]]
mz_col <- pick_col(c("mz", "mzmed", "m/z", "row m/z", "average mz"))
rt_col <- pick_col(c("rt", "rtmed", "row retention time", "average rt(min)", "average rt", "retention_time"))
if (is.null(mz_col) || is.null(rt_col)) {
  fail(sprintf("Input '%s' must contain mz and rt columns (found: %s).", opts$input, paste(cols, collapse = ", ")))
}

fids <- trimws(as.character(raw_df[[id_col]]))
mz <- suppressWarnings(as.numeric(raw_df[[mz_col]]))
rt <- suppressWarnings(as.numeric(raw_df[[rt_col]]))
valid <- is.finite(mz) & mz > 0 & is.finite(rt)
if (sum(valid) == 0L) fail("No rows with valid finite mz and rt values.")

fids <- fids[valid]
mz <- mz[valid]
rt <- rt[valid]
n <- length(fids)
rt_unit <- infer_rt_unit(rt)
rt_tol_eff <- if (identical(rt_unit, "minutes")) opts$rt_tol / 60.0 else opts$rt_tol

# Optional intensity matrix for correlation & isotope intensity direction check
ft_try <- tryCatch(read_feature_table(opts$input, allow_no_samples = TRUE), error = function(e) NULL)
imat <- NULL
mean_int <- rep(NA_real_, n)
if (!is.null(ft_try) && !is.null(ft_try$intensity_mat) && ncol(ft_try$intensity_mat) >= 3L) {
  idx_m <- match(fids, ft_try$feature_ids)
  if (!any(is.na(idx_m))) {
    imat <- ft_try$intensity_mat[idx_m, , drop = FALSE]
    mean_int <- apply(imat, 1L, mean, na.rm = TRUE)
  }
}

# Exact monoisotopic adduct mass offsets (ion_mz = M + offset for z=1, electron mass = 0.00054858 Da)
if (pol == "pos") {
  adducts <- c(
    "[M+H]+" = 1.00727645,
    "[M+NH4]+" = 18.03382555,
    "[M+Na]+" = 22.98922070,
    "[M+K]+" = 38.96315791,
    "[M+CH3OH+H]+" = 33.03349120,
    "[M+ACN+H]+" = 42.03382555
  )
  primary_adduct <- "[M+H]+"
} else {
  adducts <- c(
    "[M-H]-" = -1.00727645,
    "[M+Cl]-" = 34.96940126,
    "[M+FA-H]-" = 44.99820285,
    "[M+Hac-H]-" = 59.01385292,
    "[M+Na-2H]-" = 20.97466764
  )
  primary_adduct <- "[M-H]-"
}
neutral_losses <- c("-H2O" = 18.01056468, "-CO2" = 43.98982924, "-NH3" = 17.02654910)
C13_DIFF <- 1.00335484

# Union-find for pseudospectrum grouping
parent <- seq_len(n)
uf_find <- function(x) {
  while (parent[[x]] != x) {
    parent[[x]] <<- parent[[parent[[x]]]]
    x <- parent[[x]]
  }
  x
}
uf_union <- function(a, b) {
  ra <- uf_find(a); rb <- uf_find(b)
  if (ra != rb) parent[[rb]] <<- ra
}

ord_rt <- order(rt)
iso_note <- rep("", n)
adduct_note <- rep("", n)
nl_note <- rep("", n)
neutral_mass_est <- rep(NA_real_, n)
n_iso_edges <- 0L
n_adduct_edges <- 0L
n_nl_edges <- 0L

pair_corr_ok <- function(i, j) {
  if (opts$min_corr <= 0 || is.null(imat)) return(TRUE)
  a <- as.numeric(imat[i, ])
  b <- as.numeric(imat[j, ])
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3L) return(TRUE)
  r <- suppressWarnings(stats::cor(a[ok], b[ok]))
  is.finite(r) && r >= opts$min_corr
}

# Scan co-eluting pairs using RT-sorted sliding window
for (pos_a in seq_len(n)) {
  i <- ord_rt[[pos_a]]
  if (pos_a == n) break
  for (pos_b in (pos_a + 1L):n) {
    j <- ord_rt[[pos_b]]
    if (rt[[j]] - rt[[i]] > rt_tol_eff) break

    # Ensure lo has smaller m/z
    if (mz[[i]] <= mz[[j]]) { lo <- i; hi <- j } else { lo <- j; hi <- i }
    dm <- mz[[hi]] - mz[[lo]]
    tol_da <- max(mz[[lo]], mz[[hi]]) * opts$ppm * 1e-6

    matched_any <- FALSE

    # 1. 13C isotope check (M -> M+1)
    if (abs(dm - C13_DIFF) <= tol_da) {
      int_ok <- is.na(mean_int[[lo]]) || is.na(mean_int[[hi]]) || (mean_int[[hi]] <= mean_int[[lo]] * 1.1)
      if (int_ok && pair_corr_ok(lo, hi)) {
        iso_note[[hi]] <- paste0("[M+1] of ", fids[[lo]])
        if (!nzchar(iso_note[[lo]])) iso_note[[lo]] <- "[M]"
        uf_union(lo, hi)
        n_iso_edges <- n_iso_edges + 1L
        matched_any <- TRUE
      }
    }

    # 2. Adduct pair check (e.g., [M+H]+ vs [M+Na]+ -> diff = 21.98194 Da)
    if (!matched_any) {
      ad_names <- names(adducts)
      for (a1 in seq_along(adducts)) {
        for (a2 in seq_along(adducts)) {
          if (a1 == a2) next
          expected_dm <- adducts[[a2]] - adducts[[a1]]
          if (expected_dm <= 0) next
          if (abs(dm - expected_dm) <= tol_da && pair_corr_ok(lo, hi)) {
            m_est <- ((mz[[lo]] - adducts[[a1]]) + (mz[[hi]] - adducts[[a2]])) / 2.0
            if (m_est > 0) {
              if (!nzchar(adduct_note[[lo]])) adduct_note[[lo]] <- ad_names[[a1]]
              if (!nzchar(adduct_note[[hi]])) adduct_note[[hi]] <- ad_names[[a2]]
              if (is.na(neutral_mass_est[[lo]])) neutral_mass_est[[lo]] <- m_est
              if (is.na(neutral_mass_est[[hi]])) neutral_mass_est[[hi]] <- m_est
              uf_union(lo, hi)
              n_adduct_edges <- n_adduct_edges + 1L
              matched_any <- TRUE
              break
            }
          }
        }
        if (matched_any) break
      }
    }

    # 3. Neutral loss check
    if (!matched_any) {
      for (nl_name in names(neutral_losses)) {
        if (abs(dm - neutral_losses[[nl_name]]) <= tol_da && pair_corr_ok(lo, hi)) {
          nl_note[[lo]] <- paste0(nl_name, " of ", fids[[hi]])
          uf_union(lo, hi)
          n_nl_edges <- n_nl_edges + 1L
          break
        }
      }
    }
  }
}

roots <- vapply(seq_len(n), uf_find, integer(1))
uniq_roots <- unique(roots)
pcgroup <- sprintf("PCG%05d", match(roots, uniq_roots))

# Fill default putative neutral mass assuming primary adduct when no adduct pair found
default_nm <- mz - adducts[[primary_adduct]]
final_nm <- ifelse(is.finite(neutral_mass_est), neutral_mass_est, default_nm)
final_adduct <- ifelse(nzchar(adduct_note), adduct_note, paste0(primary_adduct, " (assumed)"))

annot_out <- data.frame(
  feature_id = fids,
  mz = round(mz, 6),
  rt = round(rt, 3),
  pcgroup = pcgroup,
  isotope = iso_note,
  adduct = final_adduct,
  neutral_loss = nl_note,
  putative_neutral_mass = round(final_nm, 6),
  msi_level = "Level 3 (putative MS1 grouping)",
  stringsAsFactors = FALSE
)

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
annot_path <- file.path(opts$output_dir, "ms1_annotations.tsv")
write_tsv_utf8(annot_out, annot_path)

artifacts <- list(
  ms1_annotations = write_artifact(
    annot_path, tool = "mb_annotate", title = "MS1 isotope/adduct grouping annotations (MSI Level 3)",
    inputs = opts$input,
    parameters = list(polarity = pol, ppm = opts$ppm, rt_tol = opts$rt_tol, rt_unit = rt_unit),
    shape = list(rows = nrow(annot_out), cols = ncol(annot_out))
  )
)

# Optional exact-mass compound database matching
n_db_matches <- 0L
if (!is.null(opts$compound_db) && nzchar(opts$compound_db)) {
  cdb <- read_table_auto(opts$compound_db)
  clc <- tolower(trimws(colnames(cdb)))
  pick_db <- function(cands) {
    for (c in cands) {
      idx <- which(clc == c)
      if (length(idx) > 0L) return(colnames(cdb)[[idx[[1L]]]])
    }
    NULL
  }
  db_id_col <- pick_db(c("compound_id", "id", "hmdb_id", "kegg_id", "chebi_id", "name", "compound_name")) %||% colnames(cdb)[[1L]]
  db_name_col <- pick_db(c("name", "compound_name", "metabolite", "title")) %||% db_id_col
  db_mass_col <- pick_db(c("exact_mass", "neutral_mass", "monoisotopic_mass", "mass", "mol_weight"))
  if (is.null(db_mass_col)) {
    fail(sprintf("compound_db '%s' must contain an exact_mass / neutral_mass / monoisotopic_mass column.", opts$compound_db))
  }
  db_masses <- suppressWarnings(as.numeric(cdb[[db_mass_col]]))
  ok_db <- is.finite(db_masses) & db_masses > 0
  cdb <- cdb[ok_db, , drop = FALSE]
  db_masses <- db_masses[ok_db]

  match_rows <- list()
  for (ad_name in names(adducts)) {
    theo_mz <- db_masses + adducts[[ad_name]]
    ord_db <- order(theo_mz)
    theo_s <- theo_mz[ord_db]
    for (i in seq_len(n)) {
      q <- mz[[i]]
      tol <- q * opts$ppm * 1e-6
      lo_idx <- findInterval(q - tol, theo_s) + 1L
      hi_idx <- findInterval(q + tol, theo_s)
      if (lo_idx <= hi_idx && lo_idx <= length(theo_s)) {
        hits <- ord_db[lo_idx:hi_idx]
        for (h in hits) {
          ppm_err <- (q - theo_mz[[h]]) / theo_mz[[h]] * 1e6
          match_rows[[length(match_rows) + 1L]] <- data.frame(
            feature_id = fids[[i]],
            query_mz = round(q, 6),
            rt = round(rt[[i]], 3),
            compound_id = as.character(cdb[[db_id_col]][[h]]),
            compound_name = as.character(cdb[[db_name_col]][[h]]),
            adduct = ad_name,
            theoretical_mz = round(theo_mz[[h]], 6),
            ppm_error = round(ppm_err, 3),
            msi_level = "Level 3 (putative MS1 exact-mass match)",
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  db_out <- if (length(match_rows) > 0L) {
    d <- do.call(rbind, match_rows)
    d[order(d$feature_id, abs(d$ppm_error)), , drop = FALSE]
  } else {
    data.frame(feature_id = character(0), query_mz = numeric(0), rt = numeric(0),
               compound_id = character(0), compound_name = character(0), adduct = character(0),
               theoretical_mz = numeric(0), ppm_error = numeric(0), msi_level = character(0),
               stringsAsFactors = FALSE)
  }
  n_db_matches <- nrow(db_out)
  db_path <- file.path(opts$output_dir, "ms1_db_matches.tsv")
  write_tsv_utf8(db_out, db_path)
  artifacts$ms1_db_matches <- write_artifact(db_path, tool = "mb_annotate", title = "MS1 exact-mass database matches (MSI Level 3)", inputs = c(opts$input, opts$compound_db))
}

emit(list(
  tool = "mb_annotate",
  polarity = pol,
  rt_unit = rt_unit,
  n_features = as.integer(n),
  n_pseudospectra = as.integer(length(uniq_roots)),
  n_isotope_pairs = as.integer(n_iso_edges),
  n_adduct_pairs = as.integer(n_adduct_edges),
  n_neutral_loss_pairs = as.integer(n_nl_edges),
  n_db_matches = as.integer(n_db_matches),
  msi_caveat = "MS1 exact-mass, isotope, and adduct grouping provides MSI Level 3 putative annotations only; confirm with MS2 spectral matching (Level 2) or authentic standards (Level 1).",
  artifacts = artifacts
))
