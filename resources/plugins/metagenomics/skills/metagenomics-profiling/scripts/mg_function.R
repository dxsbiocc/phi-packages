#!/usr/bin/env Rscript
# mg_function.R — HUMAnN3 pathway/gene-family normalization (relab / CPM) and stratified vs unstratified split.

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "HUMAnN3 pathabundance or genefamilies TSV"),
  list(flag = "--norm", dest = "norm", type = "character", default = "cpm",
       help = "Normalization mode: cpm|relab|none (default cpm)"),
  list(flag = "--drop_unmapped", dest = "drop_unmapped", type = "logical", default = TRUE,
       help = "Drop UNMAPPED and UNINTEGRATED rows before normalizing (default true)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/function",
       help = "Output directory")
), description = "Normalize and split HUMAnN3 functional tables into unstratified and species-stratified matrices.")

if (is.null(opts$input)) fail("--input is required.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
if (isTRUE(opts$drop_unmapped)) {
  drop_idx <- grepl("^(UNMAPPED|UNINTEGRATED|UNGROUPED)", rownames(mat), ignore.case = TRUE)
  mat <- mat[!drop_idx, , drop = FALSE]
}

is_strat <- grepl("\\|", rownames(mat))
mat_unstrat <- mat[!is_strat, , drop = FALSE]
mat_strat <- mat[is_strat, , drop = FALSE]

norm_fn <- function(m, mode) {
  if (nrow(m) == 0L || tolower(mode) == "none") return(m)
  rel <- to_relative(m)
  if (tolower(mode) == "cpm") return(rel * 1e6)
  rel
}

mat_unstrat_n <- norm_fn(mat_unstrat, opts$norm)
mat_strat_n <- norm_fn(mat_strat, opts$norm)

unstrat_tsv <- file.path(opts$output_dir, paste0("humann_unstratified_", tolower(opts$norm), ".tsv"))
data.table::fwrite(cbind(data.frame(feature = rownames(mat_unstrat_n), stringsAsFactors = FALSE),
                         as.data.frame(mat_unstrat_n, check.names = FALSE)),
                   unstrat_tsv, sep = "\t")

artifacts <- list(
  unstratified_tsv = write_artifact(unstrat_tsv, tool = "mg_function.R",
                                    title = "HUMAnN Unstratified Functional Matrix", inputs = opts$input)
)

if (nrow(mat_strat_n) > 0L) {
  strat_tsv <- file.path(opts$output_dir, paste0("humann_stratified_", tolower(opts$norm), ".tsv"))
  data.table::fwrite(cbind(data.frame(feature = rownames(mat_strat_n), stringsAsFactors = FALSE),
                           as.data.frame(mat_strat_n, check.names = FALSE)),
                     strat_tsv, sep = "\t")
  artifacts$stratified_tsv <- write_artifact(strat_tsv, tool = "mg_function.R",
                                             title = "HUMAnN Species-Stratified Functional Matrix", inputs = opts$input)
}

emit(list(
  tool = "mg_function.R",
  norm = tolower(opts$norm),
  n_samples = ncol(mat),
  n_unstratified_features = nrow(mat_unstrat_n),
  n_stratified_features = nrow(mat_strat_n),
  artifacts = artifacts
))
