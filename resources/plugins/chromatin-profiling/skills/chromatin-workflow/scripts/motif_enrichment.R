#!/usr/bin/env Rscript
# Thin adapter for chip_motif: flags -> config -> fragments -> JSON report.
args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[startsWith(args, "--file=")])
here <- dirname(if (length(here)) here[[1]] else ".")
source(file.path(here, "_common.R"))
source(file.path(here, "_fragments.R"))
source(file.path(here, "_config.R"))

require_bioc("Biostrings")
require_bioc("GenomicRanges")
tool_input <- data_path
tool_output <- NULL

sink(stderr())
run_fragments(c("setup", "motif"))
sink()
source(file.path(here, "reports", "motif.R"))
