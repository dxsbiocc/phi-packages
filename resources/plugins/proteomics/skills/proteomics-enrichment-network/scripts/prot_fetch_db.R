#!/usr/bin/env Rscript
# prot_fetch_db.R — Download and cache OmniPath kinase-substrate tables (for KSEA)
# or export MSigDB gene sets (hallmark / reactome / go_bp via msigdbr) as GMT files.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())

opts <- parse_cli(list(
  list(flag = "--resource", dest = "resource", type = "character", default = "kinase_substrates"),
  list(flag = "--species", dest = "species", type = "character", default = "human"),
  list(flag = "--modification", dest = "modification", type = "character", default = "phosphorylation"),
  list(flag = "--site_sep", dest = "site_sep", type = "character", default = "_"),
  list(flag = "--source_url", dest = "source_url", type = "character", default = NULL),
  list(flag = "--force", dest = "force", type = "logical", default = FALSE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Fetch OmniPath kinase-substrate tables or MSigDB GMT gene sets")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
res_type <- tolower(trimws(opts$resource))
sp <- tolower(trimws(opts$species))

if (res_type == "kinase_substrates") {
  org_id <- switch(sp, human = "9606", mouse = "10090", rat = "10116", fail("species must be human, mouse, or rat."))
  url <- if (!is.null(opts$source_url) && nzchar(opts$source_url)) {
    opts$source_url
  } else {
    paste0("https://omnipathdb.org/enzsub?organisms=", org_id, "&genesymbols=1&fields=sources,references")
  }
  out_tsv <- file.path(opts$output_dir, paste0("omnipath_kinase_substrates_", sp, ".tsv"))
  if (!file.exists(out_tsv) || opts$force) {
    tmp <- tempfile(fileext = ".tsv")
    utils::download.file(url, destfile = tmp, quiet = TRUE, mode = "wb")
    raw <- data.table::fread(tmp, data.table = FALSE)
    if (opts$modification != "all" && "modification" %in% colnames(raw)) {
      raw <- raw[tolower(as.character(raw$modification)) == tolower(opts$modification), , drop = FALSE]
    }
    enz <- if ("enzyme_genesymbol" %in% colnames(raw)) raw$enzyme_genesymbol else raw[[1L]]
    sub_g <- if ("substrate_genesymbol" %in% colnames(raw)) raw$substrate_genesymbol else raw[[2L]]
    res_t <- if ("residue_type" %in% colnames(raw)) raw$residue_type else ""
    res_o <- if ("residue_offset" %in% colnames(raw)) raw$residue_offset else ""
    out_df <- data.frame(
      kinase = as.character(enz),
      substrate = as.character(sub_g),
      site_id = paste0(sub_g, opts$site_sep, res_t, res_o),
      modification = if ("modification" %in% colnames(raw)) as.character(raw$modification) else opts$modification,
      stringsAsFactors = FALSE
    )
    out_df <- out_df[nzchar(out_df$kinase) & nzchar(out_df$substrate), , drop = FALSE]
    write_tsv(unique(out_df), out_tsv)
  }
  art <- write_artifact(out_tsv, "prot_fetch_db", "OmniPath Kinase-Substrate Table", inputs = character(0))
  emit(list(resource = res_type, species = sp, output_file = normalizePath(out_tsv, mustWork = FALSE), artifacts = list(art)))
} else {
  require_pkg("msigdbr")
  sp_name <- switch(sp, human = "Homo sapiens", mouse = "Mus musculus", fail("MSigDB GMT supports human or mouse."))
  msig_spec <- switch(
    res_type,
    hallmark = list(cat = "H", subcat = NULL),
    reactome = list(cat = "C2", subcat = "CP:REACTOME"),
    go_bp = list(cat = "C5", subcat = "GO:BP"),
    fail("resource must be kinase_substrates, hallmark, reactome, or go_bp.")
  )
  msig <- if ("collection" %in% names(formals(msigdbr::msigdbr))) {
    msigdbr::msigdbr(species = sp_name, collection = msig_spec$cat, subcollection = msig_spec$subcat)
  } else {
    msigdbr::msigdbr(species = sp_name, category = msig_spec$cat, subcategory = msig_spec$subcat)
  }
  out_gmt <- file.path(opts$output_dir, paste0("msigdb_", res_type, "_", sp, ".gmt"))
  by_gs <- lapply(
    split(as.character(msig$gene_symbol), as.character(msig$gs_name)),
    function(x) sort(unique(x[!is.na(x) & nzchar(trimws(x))]))
  )
  lines <- vapply(names(by_gs), function(nm) paste(c(nm, res_type, by_gs[[nm]]), collapse = "\t"), character(1L))
  writeLines(lines, out_gmt)
  art <- write_artifact(out_gmt, "prot_fetch_db", paste0("MSigDB ", res_type, " GMT"), inputs = character(0))
  emit(list(resource = res_type, species = sp, n_gene_sets = length(by_gs), output_file = normalizePath(out_gmt, mustWork = FALSE), artifacts = list(art)))
}
