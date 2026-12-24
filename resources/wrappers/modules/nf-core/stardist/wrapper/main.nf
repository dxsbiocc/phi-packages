#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { STARDIST } from '../main.nf'

params.image = null
params.model_path = null
params.model_name = ""
params.args = ""
params.outdir = "results"

workflow {
    image_ch = Channel
        .fromPath(params.image, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    model_ch = Channel.value([
        params.model_name,
        params.model_path ? file(params.model_path, checkIfExists: true) : []
    ])

    STARDIST(image_ch, model_ch)
}
