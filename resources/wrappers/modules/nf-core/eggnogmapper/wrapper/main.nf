#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { EGGNOGMAPPER } from '../main.nf'

params.fasta = null
params.db = null
params.search_mode = ""
params.eggnog_data_dir = null
params.args = ""
params.outdir = "results"

workflow {
    fasta_ch = Channel
        .fromPath(params.fasta, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    db_ch = Channel.value([
        params.search_mode,
        params.db ? file(params.db, checkIfExists: true) : []
    ])
    eggnog_data_dir_ch = Channel.fromPath(params.eggnog_data_dir, checkIfExists: true)

    EGGNOGMAPPER(fasta_ch, db_ch, eggnog_data_dir_ch)
}
