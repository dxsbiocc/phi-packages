#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { CHECKM2_PREDICT } from '../main.nf'

params.fasta = null
params.db = null
params.args = ""
params.outdir = "results"

workflow {
    fasta_ch = Channel
        .fromPath("${params.fasta}/*", checkIfExists: true)
        .collect()
        .map { files -> [[id: 'input'], files] }
    db_ch = Channel
        .fromPath(params.db, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }

    CHECKM2_PREDICT(fasta_ch, db_ch.first())
}
