#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { CAALM_CAALM } from '../main.nf'

params.fasta = null
params.level0 = null
params.level1 = null
params.level2 = null
params.args = ""
params.outdir = "results"

workflow {
    fasta_ch = Channel
        .fromPath(params.fasta, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    levels_ch = Channel.value([
        params.level0 ? file(params.level0, checkIfExists: true) : [],
        params.level1 ? file(params.level1, checkIfExists: true) : [],
        params.level2 ? file(params.level2, checkIfExists: true) : []
    ])

    CAALM_CAALM(fasta_ch, levels_ch)
}
