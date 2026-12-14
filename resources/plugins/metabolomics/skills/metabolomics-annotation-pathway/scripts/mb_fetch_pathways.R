#!/usr/bin/env Rscript
# On-demand fetcher for open CC0 Reactome ChEBI-to-pathway mappings.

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
  list(flag = "--species", dest = "species", type = "character", default = "Homo sapiens",
       help = "Target species name in Reactome (default 'Homo sapiens')"),
  list(flag = "--level", dest = "level", type = "character", default = "lowest",
       help = "Reactome hierarchy level: lowest (ChEBI2Reactome.txt, default) or all (ChEBI2Reactome_All_Levels.txt)"),
  list(flag = "--id_style", dest = "id_style", type = "character", default = "both",
       help = "Output ChEBI ID format: prefixed (CHEBI:123), numeric (123), or both (default)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for reactome_chebi_pathways.tsv")
), description = "Download open CC0 Reactome ChEBI-to-pathway mappings for mb_pathway")

lvl <- tolower(opts$level)
if (!(lvl %in% c("lowest", "all"))) fail("Unsupported --level (use lowest or all).")
id_style <- tolower(opts$id_style)
if (!(id_style %in% c("prefixed", "numeric", "both"))) fail("Unsupported --id_style (use prefixed, numeric, or both).")

url <- if (lvl == "all") {
  "https://reactome.org/download/current/ChEBI2Reactome_All_Levels.txt"
} else {
  "https://reactome.org/download/current/ChEBI2Reactome.txt"
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
raw_path <- file.path(opts$output_dir, basename(url))
info("Downloading Reactome CC0 mapping from ", url, " ...")
dl_ok <- tryCatch({
  utils::download.file(url, destfile = raw_path, mode = "wb", quiet = TRUE)
  TRUE
}, error = function(e) {
  fail(paste("Download failed:", conditionMessage(e)),
       fix = "Check network connectivity or provide a local KEGG/HMDB/Reactome mapping TSV to mb_pathway.R.")
})

df <- tryCatch(
  data.table::fread(raw_path, sep = "\t", header = FALSE, data.table = FALSE, quote = ""),
  error = function(e) fail(paste("Failed to parse Reactome file:", conditionMessage(e)))
)
if (ncol(df) < 6L) fail("Unexpected Reactome file format (expected >= 6 tab-separated columns).")
colnames(df)[1:6] <- c("chebi_num", "pathway_id", "url", "pathway_name", "evidence", "species")

sp_mask <- tolower(trimws(as.character(df$species))) == tolower(trimws(opts$species))
sub_df <- df[sp_mask, c("chebi_num", "pathway_id", "pathway_name"), drop = FALSE]
if (nrow(sub_df) == 0L) {
  fail(sprintf("No Reactome entries found for species '%s'.", opts$species))
}

sub_df$chebi_num <- trimws(as.character(sub_df$chebi_num))
rows_out <- if (id_style == "prefixed") {
  data.frame(
    metabolite_id = paste0("CHEBI:", sub_df$chebi_num),
    pathway_id = sub_df$pathway_id,
    pathway_name = sub_df$pathway_name,
    stringsAsFactors = FALSE
  )
} else if (id_style == "numeric") {
  data.frame(
    metabolite_id = sub_df$chebi_num,
    pathway_id = sub_df$pathway_id,
    pathway_name = sub_df$pathway_name,
    stringsAsFactors = FALSE
  )
} else {
  rbind(
    data.frame(metabolite_id = paste0("CHEBI:", sub_df$chebi_num), pathway_id = sub_df$pathway_id, pathway_name = sub_df$pathway_name, stringsAsFactors = FALSE),
    data.frame(metabolite_id = sub_df$chebi_num, pathway_id = sub_df$pathway_id, pathway_name = sub_df$pathway_name, stringsAsFactors = FALSE)
  )
}
rows_out <- unique(rows_out)

out_path <- file.path(opts$output_dir, "reactome_chebi_pathways.tsv")
write_tsv_utf8(rows_out, out_path)

artifacts <- list(
  pathway_mapping = write_artifact(
    out_path, tool = "mb_fetch_pathways", title = "Reactome ChEBI-to-pathway mapping (CC0)",
    inputs = url,
    parameters = list(species = opts$species, level = lvl, id_style = id_style),
    shape = list(rows = nrow(rows_out), cols = ncol(rows_out))
  )
)

emit(list(
  tool = "mb_fetch_pathways",
  source_url = url,
  license = "CC0",
  species = opts$species,
  n_mappings = nrow(rows_out),
  n_pathways = length(unique(rows_out$pathway_id)),
  n_metabolites = length(unique(sub_df$chebi_num)),
  sha256 = file_sha256(out_path),
  artifacts = artifacts
))
