#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GUNC_RUN } from '../main.nf'

params.fasta_files = null
params.db = null
params.args = ""
params.outdir = "results"

workflow {
    fasta_files_ch = Channel
        .fromPath(params.fasta_files, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    db_ch = params.db ? Channel.fromPath(params.db, checkIfExists: true).first() : Channel.value([])

    GUNC_RUN(fasta_files_ch, db_ch)
}
