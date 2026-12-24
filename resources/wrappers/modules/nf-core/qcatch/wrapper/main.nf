#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { QCATCH } from '../main.nf'

params.quant_dir = null
params.chemistry = ""
params.args = ""
params.outdir = "results"

workflow {
    quant_dir_ch = Channel
        .fromPath(params.quant_dir, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.chemistry, f] }

    QCATCH(quant_dir_ch)
}
