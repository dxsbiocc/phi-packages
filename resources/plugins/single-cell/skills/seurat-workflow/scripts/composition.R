#!/usr/bin/env Rscript
# Thin adapter for sc_composition: flags -> config -> fragments -> JSON report.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[startsWith(args, "--file=")])
here <- dirname(if (length(here)) here[[1]] else ".")
source(file.path(here, "_common.R"))
source(file.path(here, "_fragments.R"))

flags <- parse_flags()
input <- flag_req(flags, "input")
group_column <- flag_req(flags, "group_column")

data_path <- input
project_name <- flag_str(flags, "project", "phi")
output_object <- NULL
figures_dir <- flag_str(flags, "figures_dir")
assay <- flag_str(flags, "assay")
seed <- flag_int(flags, "seed", 42L)
min_genes <- NULL
sample_column <- flag_str(flags, "sample_column", "sample")
cluster_column <- flag_str(flags, "cluster_column", flag_str(flags, "group_by", "cell_type"))
group_by <- cluster_column
comp_case <- flag_str(flags, "case")
comp_control <- flag_str(flags, "control")
comp_transform <- flag_str(flags, "transform", "logit")
min_cells <- flag_int(flags, "min_cells", 10L)
comp_output <- flag_str(flags, "comp_output", "composition/composition_da_stats.tsv")

require_seurat()
tool_input <- input
tool_output <- NULL

sink(stderr())
run_fragments(c("setup", "load", "composition"))
sink()
source(file.path(here, "reports", "composition.R"))
