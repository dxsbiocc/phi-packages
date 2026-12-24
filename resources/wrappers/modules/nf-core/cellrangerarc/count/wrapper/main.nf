#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { CELLRANGERARC_COUNT } from '../main.nf'

params.reads = null
params.sample_type = ""
params.sub_sample = ""
params.reference = null
params.args = ""
params.outdir = "results"

workflow {
    reads_ch = Channel
        .fromPath("${params.reads}/*", checkIfExists: true)
        .collect()
        .map { files -> [[id: 'input'], params.sample_type, params.sub_sample, files] }
    reference_ch = Channel
        .fromPath(params.reference, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }

    CELLRANGERARC_COUNT(reads_ch, reference_ch.first())
}
