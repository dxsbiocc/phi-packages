#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { TRTOOLS_DUMPSTR } from '../main.nf'

params.vcf = null
params.filter_regions = null
params.filter_regions_tbi = null
params.args = ""
params.outdir = "results"

workflow {
    vcf_ch = Channel
        .fromPath(params.vcf, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    filter_ch = Channel.value([
        params.filter_regions ? file(params.filter_regions, checkIfExists: true) : [],
        params.filter_regions_tbi ? file(params.filter_regions_tbi, checkIfExists: true) : []
    ])

    TRTOOLS_DUMPSTR(vcf_ch, filter_ch)
}
