#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { ENTREZDIRECT_ESUMMARY } from '../main.nf'

params.uids_file = null
params.uid = ""
params.database = ""
params.args = ""
params.outdir = "results"

workflow {
    uids_file_ch = Channel
        .fromPath(params.uids_file, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.uid, f] }

    ENTREZDIRECT_ESUMMARY(uids_file_ch, params.database)
}
