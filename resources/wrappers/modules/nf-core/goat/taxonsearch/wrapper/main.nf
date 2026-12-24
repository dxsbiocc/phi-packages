#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GOAT_TAXONSEARCH } from '../main.nf'

params.taxa_file = null
params.taxon = ""
params.args = ""
params.outdir = "results"

workflow {
    taxa_file_ch = Channel
        .fromPath(params.taxa_file, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.taxon, f] }

    GOAT_TAXONSEARCH(taxa_file_ch)
}
