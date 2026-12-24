#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { TAXONKIT_NAME2TAXID } from '../main.nf'

params.names_txt = null
params.name = ""
params.taxdb = null
params.args = ""
params.outdir = "results"

workflow {
    names_txt_ch = Channel
        .fromPath(params.names_txt, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.name, f] }
    taxdb_ch = params.taxdb ? Channel.fromPath(params.taxdb, checkIfExists: true).first() : Channel.value([])

    TAXONKIT_NAME2TAXID(names_txt_ch, taxdb_ch)
}
