#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GLIMPSE2_SPLITREFERENCE } from '../main.nf'

params.reference = null
params.reference_index = null
params.map = null
params.input_region = ""
params.output_region = ""
params.args = ""
params.outdir = "results"

workflow {
    reference_ch = Channel
        .fromPath(params.reference, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    reference_index_ch = params.reference_index ? Channel.fromPath(params.reference_index, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    map_ch = params.map ? Channel.fromPath(params.map, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    main_ch = reference_ch
        .combine(reference_index_ch)
        .map { t -> t + [params.input_region, params.output_region] }
        .combine(map_ch)

    GLIMPSE2_SPLITREFERENCE(main_ch)
}
