#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { PRESTO_FILTERSEQ } from '../main.nf'

params.reads = null
params.args = ""
params.outdir = "results"

workflow {
    reads_ch = Channel
        .fromPath(params.reads, checkIfExists: true)
        .map { f -> [[id: f.simpleName, single_end: true], f] }

    PRESTO_FILTERSEQ(reads_ch)
}
