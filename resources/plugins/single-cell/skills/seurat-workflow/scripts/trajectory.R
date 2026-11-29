#!/usr/bin/env Rscript
# Thin adapter for sc_trajectory: flags -> config globals -> fragments -> JSON report.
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
root_cluster <- flag_str(flags, "root_cluster")
n_dcs <- flag_int(flags, "n_dcs", 10L)
dims <- flag_int(flags, "dims", 30L)
trajectory_output <- flag_str(flags, "trajectory_output", "trajectory/pseudotime_cells.tsv")

require_seurat()
tool_input <- input
tool_output <- NULL

sink(stderr())
run_fragments(c("setup", "load", "trajectory"))
if (!is.null(output)) {
  run_fragments("save")
  tool_output <- output
}
sink()
source(file.path(here, "reports", "trajectory.R"))
