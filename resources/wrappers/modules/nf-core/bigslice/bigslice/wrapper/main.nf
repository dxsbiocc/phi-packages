#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { BIGSLICE_BIGSLICE } from '../main.nf'

params.bgc = null
params.hmmdb = null
params.export_tsv = false
params.args = ""
params.outdir = "results"

workflow {
    bgc_ch = Channel
        .fromPath(params.bgc, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    hmmdb_ch = params.hmmdb ? Channel.fromPath(params.hmmdb, checkIfExists: true).first() : Channel.value([])

    BIGSLICE_BIGSLICE(bgc_ch, hmmdb_ch, params.export_tsv)
}
