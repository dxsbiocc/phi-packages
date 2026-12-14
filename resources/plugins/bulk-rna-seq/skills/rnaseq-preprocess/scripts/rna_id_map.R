#!/usr/bin/env Rscript
# rna_id_map: Strip Ensembl/RefSeq versions, optionally filter gene biotypes, and map gene IDs
# via biomaRt (Ensembl online, zero local annotation download), rtracklayer::import() (GTF/GFF3),
# custom mapping table, or AnnotationDbi (org.*.eg.db), with collision-aware aggregation.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "Input expression matrix or DE table."),
    list(flag = "--output", dest = "output", type = "character", required = TRUE, help = "Output mapped TSV path."),
    list(flag = "--source", dest = "source", type = "character", default = "auto", help = "Mapping source: auto | gtf | table | biomart | orgdb"),
    list(flag = "--gtf", dest = "gtf", type = "character", default = NULL, help = "Reference GTF/GFF3 annotation."),
    list(flag = "--mapping_table", dest = "mapping_table", type = "character", default = NULL, help = "Custom 2-column mapping TSV/CSV."),
    list(flag = "--species", dest = "species", type = "character", default = "auto", help = "Species for biomaRt/orgdb: auto | human | mouse | rat | zebrafish | fly | worm | yeast | Ensembl dataset."),
    list(flag = "--from_type", dest = "from_type", type = "character", default = "auto", help = "Source ID type for biomaRt/orgdb: auto | ensembl | symbol | entrez | refseq | uniprot | BioMart filter."),
    list(flag = "--to_type", dest = "to_type", type = "character", default = "symbol", help = "Target ID type for biomaRt/orgdb: symbol | ensembl | entrez | refseq | uniprot | BioMart attribute."),
    list(flag = "--biomart_mirror", dest = "biomart_mirror", type = "character", default = NULL, help = "Optional Ensembl mirror: www | useast | asia (auto-fallback if omitted)."),
    list(flag = "--biomart_host", dest = "biomart_host", type = "character", default = NULL, help = "Optional Ensembl host URL (e.g. https://dec2021.archive.ensembl.org for archived releases)."),
    list(flag = "--from_col", dest = "from_col", type = "character", default = "gene_id", help = "Source ID column/attribute in GTF or mapping_table."),
    list(flag = "--to_col", dest = "to_col", type = "character", default = "gene_name", help = "Target ID column/attribute in GTF or mapping_table."),
    list(flag = "--id_col", dest = "id_col", type = "character", default = NULL, help = "Gene ID column in input (default first column)."),
    list(flag = "--keep_version", dest = "keep_version", type = "logical", default = FALSE, help = "Keep .version suffix on IDs."),
    list(flag = "--table_kind", dest = "table_kind", type = "character", default = "auto", help = "auto | counts | normalized | matrix | de"),
    list(flag = "--agg_method", dest = "agg_method", type = "character", default = "auto", help = "auto | sum | mean | max_mean | min_pvalue | first"),
    list(flag = "--unmapped", dest = "unmapped", type = "character", default = "keep", help = "keep | drop"),
    list(flag = "--biotype", dest = "biotype", type = "character", default = NULL, help = "Optional comma-separated gene biotypes to retain (e.g. protein_coding; works with GTF or biomaRt).")
  ),
  description = "Map gene IDs via biomaRt (Ensembl online), rtracklayer GTF/GFF3, custom table, or org.*.eg.db with collision-aware aggregation."
)

# --- Helpers for species & ID type normalization ---

infer_species_from_ids <- function(ids) {
  sample_ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(sample_ids) == 0L) return("human")
  if (mean(grepl("^ENSMUSG", sample_ids)) > 0.3) return("mouse")
  if (mean(grepl("^ENSRNOG", sample_ids)) > 0.3) return("rat")
  if (mean(grepl("^ENSDARG", sample_ids)) > 0.3) return("zebrafish")
  if (mean(grepl("^FBgn", sample_ids)) > 0.3) return("fly")
  if (mean(grepl("^WBGene", sample_ids)) > 0.3) return("worm")
  "human"
}

resolve_biomart_dataset <- function(species) {
  sp <- tolower(trimws(species))
  switch(sp,
    human = "hsapiens_gene_ensembl",
    hsa = "hsapiens_gene_ensembl",
    hsapiens = "hsapiens_gene_ensembl",
    homo_sapiens = "hsapiens_gene_ensembl",
    mouse = "mmusculus_gene_ensembl",
    mmu = "mmusculus_gene_ensembl",
    mmusculus = "mmusculus_gene_ensembl",
    mus_musculus = "mmusculus_gene_ensembl",
    rat = "rnorvegicus_gene_ensembl",
    rno = "rnorvegicus_gene_ensembl",
    rnorvegicus = "rnorvegicus_gene_ensembl",
    zebrafish = "drerio_gene_ensembl",
    dre = "drerio_gene_ensembl",
    drerio = "drerio_gene_ensembl",
    fly = "dmelanogaster_gene_ensembl",
    dme = "dmelanogaster_gene_ensembl",
    dmelanogaster = "dmelanogaster_gene_ensembl",
    worm = "celegans_gene_ensembl",
    cel = "celegans_gene_ensembl",
    celegans = "celegans_gene_ensembl",
    yeast = "scerevisiae_gene_ensembl",
    sce = "scerevisiae_gene_ensembl",
    scerevisiae = "scerevisiae_gene_ensembl",
    species
  )
}

resolve_orgdb_pkg <- function(species) {
  sp <- tolower(trimws(species))
  switch(sp,
    human = "org.Hs.eg.db",
    hsa = "org.Hs.eg.db",
    hsapiens = "org.Hs.eg.db",
    hsapiens_gene_ensembl = "org.Hs.eg.db",
    mouse = "org.Mm.eg.db",
    mmu = "org.Mm.eg.db",
    mmusculus = "org.Mm.eg.db",
    mmusculus_gene_ensembl = "org.Mm.eg.db",
    rat = "org.Rn.eg.db",
    rno = "org.Rn.eg.db",
    rnorvegicus = "org.Rn.eg.db",
    rnorvegicus_gene_ensembl = "org.Rn.eg.db",
    zebrafish = "org.Dr.eg.db",
    dre = "org.Dr.eg.db",
    drerio = "org.Dr.eg.db",
    drerio_gene_ensembl = "org.Dr.eg.db",
    fly = "org.Dm.eg.db",
    worm = "org.Ce.eg.db",
    yeast = "org.Sc.sgd.db",
    NULL
  )
}

infer_id_type <- function(ids) {
  sample_ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(sample_ids) == 0L) return("symbol")
  if (mean(grepl("^ENS[A-Z]*G[0-9]+", sample_ids)) > 0.5) return("ensembl")
  if (mean(grepl("^[0-9]+$", sample_ids)) > 0.5) return("entrez")
  if (mean(grepl("^(NM_|NR_|XM_|XR_)", sample_ids)) > 0.5) return("refseq")
  "symbol"
}

to_biomart_attr <- function(id_type) {
  switch(tolower(trimws(id_type)),
    ensembl = "ensembl_gene_id",
    ensembl_id = "ensembl_gene_id",
    gene_id = "ensembl_gene_id",
    symbol = "external_gene_name",
    gene_name = "external_gene_name",
    gene_symbol = "external_gene_name",
    entrez = "entrezgene_id",
    entrezid = "entrezgene_id",
    refseq = "refseq_mrna",
    uniprot = "uniprotswissprot",
    id_type
  )
}

to_orgdb_keytype <- function(id_type) {
  switch(tolower(trimws(id_type)),
    ensembl = "ENSEMBL",
    ensembl_gene_id = "ENSEMBL",
    gene_id = "ENSEMBL",
    symbol = "SYMBOL",
    external_gene_name = "SYMBOL",
    hgnc_symbol = "SYMBOL",
    mgi_symbol = "SYMBOL",
    gene_name = "SYMBOL",
    entrez = "ENTREZID",
    entrezgene_id = "ENTREZID",
    refseq = "REFSEQ",
    refseq_mrna = "REFSEQ",
    uniprot = "UNIPROT",
    uniprotswissprot = "UNIPROT",
    toupper(id_type)
  )
}

query_biomart <- function(keys, dataset, filter_attr, target_attr, fetch_biotype = FALSE, mirror = NULL, host = NULL, chunk_size = 2000L) {
  if (!requireNamespace("biomaRt", quietly = TRUE)) {
    stop("biomaRt package is not installed.")
  }
  mart <- NULL
  last_err <- NULL
  if (!is.null(host) && nzchar(host)) {
    mart <- tryCatch(
      suppressMessages(biomaRt::useEnsembl(biomart = "genes", dataset = dataset, host = host)),
      error = function(e) { last_err <<- conditionMessage(e); NULL }
    )
  } else {
    mirrors <- if (!is.null(mirror) && nzchar(mirror)) c(mirror) else c("www", "useast", "asia")
    for (m in mirrors) {
      mart <- tryCatch(
        suppressMessages(biomaRt::useEnsembl(biomart = "genes", dataset = dataset, mirror = m)),
        error = function(e) { last_err <<- conditionMessage(e); NULL }
      )
      if (!is.null(mart)) break
    }
  }
  if (is.null(mart)) {
    stop(sprintf("Failed to connect to Ensembl BioMart (%s): %s", dataset, last_err %||% "unknown error"))
  }

  attrs <- unique(c(filter_attr, target_attr, if (fetch_biotype) "gene_biotype"))
  ukeys <- unique(keys[!is.na(keys) & nzchar(keys)])
  if (length(ukeys) == 0L) return(data.frame())

  chunks <- split(ukeys, ceiling(seq_along(ukeys) / chunk_size))
  res_list <- vector("list", length(chunks))
  for (i in seq_along(chunks)) {
    res_list[[i]] <- suppressMessages(
      biomaRt::getBM(
        attributes = attrs,
        filters = filter_attr,
        values = chunks[[i]],
        mart = mart
      )
    )
  }
  do.call(rbind, res_list)
}

# --- Read input & infer table/aggregation mode ---

df <- read_table_auto(opts$input)
id_col <- opts$id_col %||% colnames(df)[[1L]]
if (!(id_col %in% colnames(df))) fail(sprintf("id_col '%s' not found in input.", id_col))

raw_ids <- trimws(as.character(df[[id_col]]))
n_input <- nrow(df)
strip_ver <- !isTRUE(opts$keep_version)
clean_ids <- if (strip_ver) sub("\\.[0-9]+$", "", raw_ids) else raw_ids
n_ver_stripped <- sum(clean_ids != raw_ids, na.rm = TRUE)

lower_cols <- tolower(colnames(df))
is_de <- any(lower_cols %in% c("log2foldchange", "log2fc", "logfc", "padj", "pvalue"))
table_kind <- opts$table_kind
if (identical(table_kind, "auto")) {
  if (is_de) {
    table_kind <- "de"
  } else {
    num_cols <- setdiff(colnames(df), id_col)
    m <- do.call(cbind, lapply(df[, num_cols, drop = FALSE], function(x) suppressWarnings(as.numeric(x))))
    table_kind <- if (!is.null(m) && identical(infer_value_kind(m), "raw_counts")) "counts" else "normalized"
  }
}
agg_method <- opts$agg_method
if (identical(agg_method, "auto")) {
  agg_method <- switch(table_kind, counts = "sum", de = "min_pvalue", "max_mean")
}

warnings_list <- character(0)
biotypes <- split_csv_arg(opts$biotype)
species_resolved <- if (identical(tolower(opts$species), "auto")) infer_species_from_ids(clean_ids) else opts$species
from_type_resolved <- if (identical(tolower(opts$from_type), "auto")) infer_id_type(clean_ids) else opts$from_type
to_type_resolved <- opts$to_type

# Determine mapping source
source_choice <- tolower(trimws(opts$source))
if (identical(source_choice, "auto")) {
  if (!is.null(opts$gtf) && nzchar(opts$gtf)) {
    source_choice <- "gtf"
  } else if (!is.null(opts$mapping_table) && nzchar(opts$mapping_table)) {
    source_choice <- "table"
  } else {
    org_pkg <- resolve_orgdb_pkg(species_resolved)
    has_orgdb <- !is.null(org_pkg) && requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace(org_pkg, quietly = TRUE)
    # Prefer biomaRt when biotype filtering is requested (orgDb lacks biotype) or local orgDb is absent
    if ((length(biotypes) > 0L || !has_orgdb) && requireNamespace("biomaRt", quietly = TRUE)) {
      source_choice <- "biomart"
    } else if (has_orgdb) {
      source_choice <- "orgdb"
    } else if (requireNamespace("biomaRt", quietly = TRUE)) {
      source_choice <- "biomart"
    } else {
      source_choice <- "none"
    }
  }
}

id_map <- NULL
biotype_map <- NULL
mapping_source_used <- source_choice

if (identical(source_choice, "gtf")) {
  if (is.null(opts$gtf) || !file.exists(opts$gtf)) fail(paste("GTF file not found:", opts$gtf %||% "<missing>"))
  if (!requireNamespace("rtracklayer", quietly = TRUE)) fail("rtracklayer is required to parse GTF/GFF3.")
  gr <- suppressWarnings(rtracklayer::import(opts$gtf))
  m <- as.data.frame(S4Vectors::mcols(gr))
  if (!(opts$from_col %in% colnames(m)) || !(opts$to_col %in% colnames(m))) {
    fail(sprintf("GTF missing '%s' or '%s' attribute.", opts$from_col, opts$to_col))
  }
  src <- if (strip_ver) sub("\\.[0-9]+$", "", as.character(m[[opts$from_col]])) else as.character(m[[opts$from_col]])
  dst <- as.character(m[[opts$to_col]])
  valid <- !is.na(src) & nzchar(src) & !is.na(dst) & nzchar(dst)
  map_df <- unique(data.frame(src = src[valid], dst = dst[valid], stringsAsFactors = FALSE))
  map_df <- map_df[!duplicated(map_df$src), , drop = FALSE]
  id_map <- setNames(map_df$dst, map_df$src)
  bt_col <- intersect(c("gene_type", "gene_biotype", "biotype"), colnames(m))
  if (length(bt_col) > 0L) {
    bt_df <- unique(data.frame(src = src[valid], bt = as.character(m[[bt_col[[1L]]]][valid]), stringsAsFactors = FALSE))
    bt_df <- bt_df[!duplicated(bt_df$src), , drop = FALSE]
    biotype_map <- setNames(bt_df$bt, bt_df$src)
  }
} else if (identical(source_choice, "table")) {
  if (is.null(opts$mapping_table) || !file.exists(opts$mapping_table)) fail(paste("Mapping table not found:", opts$mapping_table %||% "<missing>"))
  mt <- read_table_auto(opts$mapping_table)
  if (ncol(mt) < 2L) fail("Mapping table must have at least 2 columns (from_id, to_id).")
  fc <- if (opts$from_col %in% colnames(mt)) opts$from_col else colnames(mt)[[1L]]
  tc <- if (opts$to_col %in% colnames(mt)) opts$to_col else colnames(mt)[[2L]]
  src <- if (strip_ver) sub("\\.[0-9]+$", "", trimws(as.character(mt[[fc]]))) else trimws(as.character(mt[[fc]]))
  dst <- trimws(as.character(mt[[tc]]))
  valid <- !is.na(src) & nzchar(src) & !is.na(dst) & nzchar(dst)
  map_df <- unique(data.frame(src = src[valid], dst = dst[valid], stringsAsFactors = FALSE))
  map_df <- map_df[!duplicated(map_df$src), , drop = FALSE]
  id_map <- setNames(map_df$dst, map_df$src)
} else if (identical(source_choice, "biomart")) {
  dataset <- resolve_biomart_dataset(species_resolved)
  filter_attr <- to_biomart_attr(from_type_resolved)
  target_attr <- to_biomart_attr(to_type_resolved)
  need_bt <- length(biotypes) > 0L

  bm <- tryCatch(
    query_biomart(
      keys = clean_ids,
      dataset = dataset,
      filter_attr = filter_attr,
      target_attr = target_attr,
      fetch_biotype = need_bt,
      mirror = opts$biomart_mirror,
      host = opts$biomart_host
    ),
    error = function(e) {
      # If auto mode failed due to network/Ensembl outage, fall back to orgdb when available
      org_pkg <- resolve_orgdb_pkg(species_resolved)
      if (identical(tolower(opts$source), "auto") && !is.null(org_pkg) &&
          requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace(org_pkg, quietly = TRUE)) {
        warnings_list <<- c(warnings_list, sprintf("biomaRt query failed (%s); falling back to %s.", conditionMessage(e), org_pkg))
        return(NULL)
      }
      fail(sprintf("biomaRt mapping failed: %s", conditionMessage(e)))
    }
  )

  if (!is.null(bm) && nrow(bm) > 0L) {
    src <- trimws(as.character(bm[[filter_attr]]))
    dst <- trimws(as.character(bm[[target_attr]]))
    valid <- !is.na(src) & nzchar(src) & !is.na(dst) & nzchar(dst)
    map_df <- unique(data.frame(src = src[valid], dst = dst[valid], stringsAsFactors = FALSE))
    map_df <- map_df[!duplicated(map_df$src), , drop = FALSE]
    id_map <- setNames(map_df$dst, map_df$src)
    mapping_source_used <- paste0("biomart:", dataset)

    if (need_bt && ("gene_biotype" %in% colnames(bm))) {
      bt_src <- trimws(as.character(bm[[filter_attr]]))
      bt_val <- trimws(as.character(bm[["gene_biotype"]]))
      bt_valid <- !is.na(bt_src) & nzchar(bt_src) & !is.na(bt_val) & nzchar(bt_val)
      bt_df <- unique(data.frame(src = bt_src[bt_valid], bt = bt_val[bt_valid], stringsAsFactors = FALSE))
      bt_df <- bt_df[!duplicated(bt_df$src), , drop = FALSE]
      biotype_map <- setNames(bt_df$bt, bt_df$src)
    }
  } else if (is.null(bm)) {
    source_choice <- "orgdb"
  } else {
    warnings_list <- c(warnings_list, sprintf("biomaRt (%s) returned 0 matches for filter '%s'.", dataset, filter_attr))
    mapping_source_used <- paste0("biomart:", dataset)
  }
}

if (identical(source_choice, "orgdb")) {
  org_pkg <- resolve_orgdb_pkg(species_resolved)
  if (is.null(org_pkg) || !requireNamespace("AnnotationDbi", quietly = TRUE) || !requireNamespace(org_pkg, quietly = TRUE)) {
    fail(sprintf("AnnotationDbi / %s not installed for species '%s'. Use --source biomart or pass --gtf / --mapping_table.", org_pkg %||% "org.*.eg.db", species_resolved))
  }
  kt_from <- to_orgdb_keytype(from_type_resolved)
  kt_to <- to_orgdb_keytype(to_type_resolved)
  mapping_source_used <- paste0("orgdb:", org_pkg)
  if (!identical(kt_from, kt_to)) {
    org_db <- getExportedValue(org_pkg, org_pkg)
    mapped_vec <- suppressMessages(AnnotationDbi::mapIds(
      org_db,
      keys = unique(clean_ids),
      column = kt_to,
      keytype = kt_from,
      multiVals = "first"
    ))
    id_map <- mapped_vec[!is.na(mapped_vec) & nzchar(mapped_vec)]
  }
}

# Biotype filtering
n_bt_filtered <- 0L
keep_rows <- rep(TRUE, n_input)
if (length(biotypes) > 0L && !is.null(biotype_map)) {
  row_bt <- unname(biotype_map[clean_ids])
  keep_rows <- !is.na(row_bt) & (row_bt %in% biotypes)
  n_bt_filtered <- sum(!keep_rows)
} else if (length(biotypes) > 0L) {
  warnings_list <- c(warnings_list, "Biotype filter requested but no biotype attribute available (use --gtf or --source biomart).")
}

df <- df[keep_rows, , drop = FALSE]
clean_ids <- clean_ids[keep_rows]

# Apply mapping
if (!is.null(id_map)) {
  mapped <- unname(id_map[clean_ids])
  is_mapped <- !is.na(mapped) & nzchar(mapped)
  n_mapped <- sum(is_mapped)
  n_unmapped <- sum(!is_mapped)
  if (identical(opts$unmapped, "drop")) {
    df <- df[is_mapped, , drop = FALSE]
    final_ids <- mapped[is_mapped]
  } else {
    final_ids <- ifelse(is_mapped, mapped, clean_ids)
  }
} else {
  n_mapped <- nrow(df)
  n_unmapped <- 0L
  final_ids <- clean_ids
}

df[[id_col]] <- final_ids
n_before_agg <- nrow(df)

# Collision-aware aggregation
other_cols <- setdiff(colnames(df), id_col)
if (any(duplicated(final_ids))) {
  if (identical(agg_method, "sum")) {
    dt <- data.table::as.data.table(df)
    num_cols <- other_cols[vapply(df[, other_cols, drop = FALSE], function(x) all(is.finite(suppressWarnings(as.numeric(x))) | is.na(x)), logical(1L))]
    for (nc in num_cols) dt[[nc]] <- suppressWarnings(as.numeric(dt[[nc]]))
    out_df <- as.data.frame(dt[, lapply(.SD, function(x) if (is.numeric(x)) sum(x, na.rm = TRUE) else x[[1L]]), by = id_col, .SDcols = other_cols])
  } else if (identical(agg_method, "mean")) {
    dt <- data.table::as.data.table(df)
    num_cols <- other_cols[vapply(df[, other_cols, drop = FALSE], function(x) all(is.finite(suppressWarnings(as.numeric(x))) | is.na(x)), logical(1L))]
    for (nc in num_cols) dt[[nc]] <- suppressWarnings(as.numeric(dt[[nc]]))
    out_df <- as.data.frame(dt[, lapply(.SD, function(x) if (is.numeric(x)) mean(x, na.rm = TRUE) else x[[1L]]), by = id_col, .SDcols = other_cols])
  } else if (identical(agg_method, "min_pvalue")) {
    p_idx <- which(tolower(colnames(df)) %in% c("padj", "fdr", "pvalue", "pval"))
    if (length(p_idx) == 0L) fail("--agg_method min_pvalue requires a padj/fdr/pvalue column.")
    pcol <- colnames(df)[p_idx[[1L]]]
    pvals <- suppressWarnings(as.numeric(df[[pcol]]))
    pvals[is.na(pvals)] <- 1.0
    ord <- order(final_ids, pvals)
    df_ord <- df[ord, , drop = FALSE]
    out_df <- df_ord[!duplicated(df_ord[[id_col]]), , drop = FALSE]
  } else if (identical(agg_method, "first")) {
    out_df <- df[!duplicated(df[[id_col]]), , drop = FALSE]
  } else {
    num_mat <- do.call(cbind, lapply(df[, other_cols, drop = FALSE], function(x) suppressWarnings(as.numeric(x))))
    if (!is.matrix(num_mat)) num_mat <- matrix(num_mat, nrow = nrow(df))
    rmean <- rowMeans(num_mat, na.rm = TRUE)
    rmean[!is.finite(rmean)] <- -Inf
    ord <- order(final_ids, -rmean)
    df_ord <- df[ord, , drop = FALSE]
    out_df <- df_ord[!duplicated(df_ord[[id_col]]), , drop = FALSE]
  }
} else {
  out_df <- df
}
rownames(out_df) <- NULL
n_collisions_merged <- as.integer(n_before_agg - nrow(out_df))

write_tsv_utf8(out_df, opts$output)
inputs_used <- c(opts$input, opts$gtf %||% "", opts$mapping_table %||% "")
params_used <- list(
  mapping_source = mapping_source_used,
  species = species_resolved,
  from_type = from_type_resolved,
  to_type = to_type_resolved,
  table_kind = table_kind,
  agg_method = agg_method,
  strip_version = strip_ver,
  biotype = biotypes
)
artifacts <- list(
  write_artifact(opts$output, "rna_id_map", "ID-mapped RNA-seq table", inputs = inputs_used, parameters = params_used, shape = dim(out_df))
)

emit(list(
  tool = "rna_id_map",
  input = opts$input,
  output = opts$output,
  mapping_source = mapping_source_used,
  species = species_resolved,
  from_type = from_type_resolved,
  to_type = to_type_resolved,
  table_kind = table_kind,
  agg_method = agg_method,
  strip_version = isTRUE(strip_ver),
  biotype_filter = if (length(biotypes) > 0L) as.list(biotypes) else NULL,
  n_input_rows = as.integer(n_input),
  n_versions_stripped = as.integer(n_ver_stripped),
  n_biotype_filtered = as.integer(n_bt_filtered),
  n_mapped = as.integer(n_mapped),
  n_unmapped = as.integer(n_unmapped),
  n_collisions_merged = n_collisions_merged,
  n_output_genes = as.integer(nrow(out_df)),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
