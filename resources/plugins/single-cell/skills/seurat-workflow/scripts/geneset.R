#!/usr/bin/env Rscript
# Thin adapter for sc_geneset: flags -> config -> fragments -> JSON report.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[startsWith(args, "--file=")])
here <- dirname(if (length(here)) here[[1]] else ".")
source(file.path(here, "_common.R"))
source(file.path(here, "_fragments.R"))

flags <- parse_flags()
input <- flag_req(flags, "input")
output <- flag_str(flags, "output")

data_path <- input
project_name <- flag_str(flags, "project", "phi")
output_object <- output
figures_dir <- flag_str(flags, "figures_dir")
assay <- flag_str(flags, "assay")
seed <- flag_int(flags, "seed", 42L)
min_genes <- NULL
group_by <- flag_str(flags, "group_by", "seurat_clusters")
genesets_path <- flag_str(flags, "genesets_path")
geneset_n_bins <- flag_int(flags, "n_bins", 25L)
geneset_ctrl_size <- flag_int(flags, "ctrl_size", 50L)
geneset_output <- flag_str(flags, "geneset_output", "geneset/cluster_geneset_scores.tsv")

require_seurat()
tool_input <- input
tool_output <- NULL

sink(stderr())
run_fragments(c("setup", "load", "geneset"))
if (!is.null(output)) {
  run_fragments("save")
  tool_output <- output
}
sink()
source(file.path(here, "reports", "geneset.R"))
