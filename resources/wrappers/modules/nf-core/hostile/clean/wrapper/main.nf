#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { HOSTILE_CLEAN } from '../main.nf'

params.reads = null
params.reference_dir = null
params.reference_name = ""
params.args = ""
params.outdir = "results"

workflow {
    reads_ch = Channel
        .fromPath("${params.reads}/*", checkIfExists: true)
        .collect()
        .map { files -> [[id: 'input', single_end: files.size() == 1], files] }
    ref_ch = Channel.value([
        params.reference_name,
        params.reference_dir ? file(params.reference_dir, checkIfExists: true) : []
    ])

    HOSTILE_CLEAN(reads_ch, ref_ch)
}
