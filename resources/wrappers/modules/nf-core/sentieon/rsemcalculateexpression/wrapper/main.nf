#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SENTIEON_RSEMCALCULATEEXPRESSION } from '../main.nf'

params.reads = null
params.index = null
params.args = ""
params.outdir = "results"

workflow {
    reads_ch = Channel
        .fromFilePairs(params.reads, size: -1)
        .map { sample, reads -> [[id: sample, single_end: reads instanceof List ? reads.size() == 1 : true], reads] }
    index_ch = params.index ? Channel.fromPath(params.index, checkIfExists: true).first() : Channel.value([])

    SENTIEON_RSEMCALCULATEEXPRESSION(reads_ch, index_ch)
}
