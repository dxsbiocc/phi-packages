#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GLIMPSE2_CHUNK } from '../main.nf'

params.input = null
params.input_index = null
params.map = null
params.region = ""
params.model = ""
params.args = ""
params.outdir = "results"

workflow {
    input_ch = Channel
        .fromPath(params.input, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    input_index_ch = params.input_index ? Channel.fromPath(params.input_index, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    map_ch = params.map ? Channel.fromPath(params.map, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    main_ch = input_ch
        .combine(input_index_ch)
        .map { t -> t + [params.region] }
        .combine(map_ch)

    GLIMPSE2_CHUNK(main_ch, params.model)
}
