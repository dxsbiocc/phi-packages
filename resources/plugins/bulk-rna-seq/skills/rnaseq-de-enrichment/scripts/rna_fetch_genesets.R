#!/usr/bin/env Rscript
# rna_fetch_genesets: Export curated MSigDB GMT gene sets directly from Bioconductor/CRAN
# msigdbr (Hallmark, KEGG, Reactome, WikiPathways, GO:BP/CC/MF, Oncogenic, Immunologic),
# with optional custom URL download fallback.

suppressPackageStartupMessages({
  library(jsonlite)
  library(msigdbr)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--collection", dest = "collection", type = "character", default = "hallmark", help = "hallmark | reactome | kegg | kegg_medicus | wikipathways | go_bp | go_cc | go_mf | celltype | c6 | c7 | c8 | collectri"),
    list(flag = "--species", dest = "species", type = "character", default = "human", help = "human | mouse | rat | zebrafish | fly | worm | yeast"),
    list(flag = "--source_url", dest = "source_url", type = "character", default = NULL, help = "Optional direct GMT/TSV URL override."),
    list(flag = "--force", dest = "force", type = "logical", default = FALSE, help = "Overwrite cached file if present."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory.")
  ),
  description = "Fetch MSigDB gene-set collections as GMT via msigdbr or CollecTRI TF regulons via decoupleR."
)

sp_map <- c(
  human = "Homo sapiens", hs = "Homo sapiens", hsa = "Homo sapiens", "homo sapiens" = "Homo sapiens",
  mouse = "Mus musculus", mm = "Mus musculus", mmu = "Mus musculus", "mus musculus" = "Mus musculus",
  rat = "Rattus norvegicus", rn = "Rattus norvegicus", "rattus norvegicus" = "Rattus norvegicus",
  zebrafish = "Danio rerio", dre = "Danio rerio", "danio rerio" = "Danio rerio",
  fly = "Drosophila melanogaster", dme = "Drosophila melanogaster", "drosophila melanogaster" = "Drosophila melanogaster",
  worm = "Caenorhabditis elegans", cel = "Caenorhabditis elegans", "caenorhabditis elegans" = "Caenorhabditis elegans",
  yeast = "Saccharomyces cerevisiae", sce = "Saccharomyces cerevisiae", "saccharomyces cerevisiae" = "Saccharomyces cerevisiae"
)
sp_key <- tolower(trimws(opts$species))
sp_full <- unname(sp_map[sp_key])
if (is.na(sp_full)) fail(sprintf("Unsupported species '%s' (choose human, mouse, rat, zebrafish, fly, worm, or yeast).", opts$species))

col_key <- tolower(trimws(opts$collection))
outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Special case: CollecTRI signed TF regulon network (TSV via decoupleR)
if (identical(col_key, "collectri")) {
  out_tsv <- file.path(outdir, sprintf("collectri_%s.tsv", sp_key))
  cached <- FALSE
  source_url <- opts$source_url %||% sprintf("decoupleR://collectri/%s", sp_key)
  if (file.exists(out_tsv) && !isTRUE(opts$force)) {
    cached <- TRUE
  } else if (!is.null(opts$source_url) && nzchar(opts$source_url)) {
    tryCatch(
      utils::download.file(opts$source_url, destfile = out_tsv, quiet = TRUE, mode = "wb"),
      error = function(e) fail(paste("Failed to download CollecTRI from source_url:", conditionMessage(e)))
    )
  } else {
    if (!requireNamespace("decoupleR", quietly = TRUE)) {
      fail("decoupleR is required to fetch CollecTRI regulons (or supply --source_url).")
    }
    org_dc <- switch(sp_key, human = "human", hs = "human", hsa = "human", mouse = "mouse", mm = "mouse", mmu = "mouse", rat = "rat", rn = "rat",
                     fail(sprintf("CollecTRI via decoupleR supports human, mouse, or rat (got '%s').", opts$species)))
    net_df <- tryCatch(
      as.data.frame(decoupleR::get_collectri(organism = org_dc, split_complexes = FALSE)),
      error = function(e) fail(paste("decoupleR::get_collectri failed:", conditionMessage(e)))
    )
    write_tsv_utf8(net_df, out_tsv)
  }
  net_tbl <- read_table_auto(out_tsv)
  sha <- file_sha256(out_tsv)
  emit(list(
    tool = "rna_fetch_genesets",
    engine = "decoupleR::get_collectri",
    collection = "collectri",
    species = sp_full,
    source_label = "CollecTRI Signed TF Regulon Network",
    source_url = source_url,
    output_path = out_tsv,
    format = "tsv",
    n_sets = as.integer(length(unique(net_tbl[[1L]]))),
    n_entries = as.integer(nrow(net_tbl)),
    sha256 = sha,
    cached = isTRUE(cached),
    downloaded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    artifacts = list()
  ))
}

col_spec <- switch(
  col_key,
  hallmark = list(cat = "H", subcat = NULL, label = "MSigDB Hallmark (H)"),
  h = list(cat = "H", subcat = NULL, label = "MSigDB Hallmark (H)"),
  reactome = list(cat = "C2", subcat = "CP:REACTOME", label = "MSigDB Reactome (C2:CP:REACTOME)"),
  kegg = list(cat = "C2", subcat = "CP:KEGG_LEGACY", label = "MSigDB KEGG (C2:CP:KEGG)"),
  kegg_medicus = list(cat = "C2", subcat = "CP:KEGG_MEDICUS", label = "MSigDB KEGG Medicus"),
  wikipathways = list(cat = "C2", subcat = "CP:WIKIPATHWAYS", label = "MSigDB WikiPathways"),
  go_bp = list(cat = "C5", subcat = "GO:BP", label = "MSigDB GO Biological Process"),
  go_cc = list(cat = "C5", subcat = "GO:CC", label = "MSigDB GO Cellular Component"),
  go_mf = list(cat = "C5", subcat = "GO:MF", label = "MSigDB GO Molecular Function"),
  celltype = list(cat = "C8", subcat = NULL, label = "MSigDB Cell Type Signatures (C8)"),
  c6 = list(cat = "C6", subcat = NULL, label = "MSigDB Oncogenic Signatures (C6)"),
  c7 = list(cat = "C7", subcat = NULL, label = "MSigDB Immunologic Signatures (C7)"),
  c8 = list(cat = "C8", subcat = NULL, label = "MSigDB Cell Type Signatures (C8)"),
  fail(sprintf("Unsupported collection '%s'.", opts$collection))
)

out_gmt <- file.path(outdir, sprintf("%s_%s.gmt", col_key, sp_key))
cached <- FALSE
source_url <- opts$source_url %||% sprintf("msigdbr://%s/%s", sp_full, paste(c(col_spec$cat, col_spec$subcat), collapse = ":"))

if (file.exists(out_gmt) && !isTRUE(opts$force)) {
  cached <- TRUE
} else if (!is.null(opts$source_url) && nzchar(opts$source_url)) {
  tryCatch(
    utils::download.file(opts$source_url, destfile = out_gmt, quiet = TRUE, mode = "wb"),
    error = function(e) fail(paste("Failed to download GMT from source_url:", conditionMessage(e)))
  )
} else {
  # Handle both msigdbr 7.x (category/subcategory) and 10.x (collection/subcollection)
  msig_df <- tryCatch({
    if ("collection" %in% names(formals(msigdbr::msigdbr))) {
      msigdbr::msigdbr(species = sp_full, collection = col_spec$cat, subcollection = col_spec$subcat)
    } else {
      msigdbr::msigdbr(species = sp_full, category = col_spec$cat, subcategory = col_spec$subcat)
    }
  }, error = function(e) {
    # Fallback for KEGG name differences between msigdbr versions
    if (col_key == "kegg") {
      msigdbr::msigdbr(species = sp_full, category = "C2", subcategory = "CP:KEGG")
    } else {
      fail(paste("msigdbr query failed:", conditionMessage(e)))
    }
  })

  if (nrow(msig_df) == 0L) fail("msigdbr returned 0 gene-set rows.")
  by_set <- split(unique(msig_df[, c("gs_name", "gene_symbol")])$gene_symbol,
                  unique(msig_df[, c("gs_name", "gene_symbol")])$gs_name)
  lines <- vapply(names(by_set), function(nm) {
    paste(c(nm, col_spec$label, sort(unique(by_set[[nm]]))), collapse = "\t")
  }, character(1L))
  writeLines(lines, con = out_gmt, useBytes = TRUE)
}

gs <- read_gmt(out_gmt)
n_sets <- length(gs)
n_entries <- sum(vapply(gs, length, integer(1L)))
sha <- file_sha256(out_gmt)

emit(list(
  tool = "rna_fetch_genesets",
  engine = "msigdbr",
  collection = col_key,
  species = sp_full,
  source_label = col_spec$label,
  source_url = source_url,
  output_path = out_gmt,
  format = "gmt",
  n_sets = as.integer(n_sets),
  n_entries = as.integer(n_entries),
  sha256 = sha,
  cached = isTRUE(cached),
  downloaded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  artifacts = list()
))
