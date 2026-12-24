#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { METASPACE_DOWNLOAD } from '../main.nf'

params.dataset_id = ""
params.database = ""
params.version = ""
params.outdir = "results"

workflow {
    METASPACE_DOWNLOAD(Channel.value([params.dataset_id, params.database, params.version]))
}
