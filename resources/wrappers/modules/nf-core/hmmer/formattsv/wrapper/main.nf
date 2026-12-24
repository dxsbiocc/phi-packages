#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { HMMER_FORMATTSV } from '../main.nf'

params.files = null
params.labels = ""
params.format = ""
params.outdir = "results"

workflow {
    files_ch = Channel
        .fromPath(params.files, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.labels, f] }

    HMMER_FORMATTSV(files_ch, params.format)
}
