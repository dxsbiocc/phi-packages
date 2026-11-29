#!/usr/bin/env Rscript
# Thin adapter for sc_regulon: flags -> config globals -> fragments -> JSON report.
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
regulons_path <- flag_str(flags, "regulons_path")
regulon_method <- flag_str(flags, "regulon_method", "aucell")
regulon_top_frac <- flag_num(flags, "top_frac", 0.05)
regulon_min_targets <- flag_int(flags, "min_targets", 5L)
regulon_output <- flag_str(flags, "regulon_output", "regulon/regulon_activity.tsv")

require_seurat()
tool_input <- input
tool_output <- NULL

sink(stderr())
run_fragments(c("setup", "load", "regulon"))
if (!is.null(output)) {
  run_fragments("save")
  tool_output <- output
}
sink()
source(file.path(here, "reports", "regulon.R"))
