#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SHAPEIT5_SWITCH } from '../main.nf'

params.estimate = null
params.estimate_index = null
params.pedigree = null
params.truth = null
params.truth_index = null
params.freq = null
params.freq_index = null
params.region = ""
params.args = ""
params.outdir = "results"

workflow {
    estimate_ch = Channel
        .fromPath(params.estimate, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    estimate_index_ch = params.estimate_index ? Channel.fromPath(params.estimate_index, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    pedigree_ch = params.pedigree ? Channel.fromPath(params.pedigree, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    truth_ch = params.truth ? Channel.fromPath(params.truth, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    truth_index_ch = params.truth_index ? Channel.fromPath(params.truth_index, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    freq_ch = params.freq ? Channel.fromPath(params.freq, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    freq_index_ch = params.freq_index ? Channel.fromPath(params.freq_index, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    main_ch = estimate_ch
        .combine(estimate_index_ch)
        .map { t -> t + [params.region] }
        .combine(pedigree_ch)
        .combine(truth_ch)
        .combine(truth_index_ch)
        .combine(freq_ch)
        .combine(freq_index_ch)

    SHAPEIT5_SWITCH(main_ch)
}
