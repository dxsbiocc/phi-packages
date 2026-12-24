#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { JUICERTOOLS_PRE } from '../main.nf'

params.pairs = null
params.chromsizes = null
params.genome_id = ""
params.args = ""
params.outdir = "results"

workflow {
    pairs_ch = Channel
        .fromPath(params.pairs, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    chromsizes_ch = Channel
        .fromPath(params.chromsizes, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.genome_id, f] }

    JUICERTOOLS_PRE(pairs_ch, chromsizes_ch.first())
}
