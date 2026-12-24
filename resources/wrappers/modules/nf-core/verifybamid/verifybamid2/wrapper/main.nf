#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { VERIFYBAMID_VERIFYBAMID2 } from '../main.nf'

params.bam = null
params.bai = null
params.svd_ud = null
params.svd_mu = null
params.svd_bed = null
params.refvcf = null
params.references = null
params.args = ""
params.outdir = "results"

workflow {
    bam_ch = Channel
        .fromPath(params.bam, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    bai_ch = params.bai ? Channel.fromPath(params.bai, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    svd_ch = Channel.value([
        params.svd_ud ? file(params.svd_ud, checkIfExists: true) : [],
        params.svd_mu ? file(params.svd_mu, checkIfExists: true) : [],
        params.svd_bed ? file(params.svd_bed, checkIfExists: true) : []
    ])
    refvcf_ch = params.refvcf ? Channel.fromPath(params.refvcf, checkIfExists: true).first() : Channel.value([])
    references_ch = params.references ? Channel.fromPath(params.references, checkIfExists: true).first() : Channel.value([])

    VERIFYBAMID_VERIFYBAMID2(bam_ch.combine(bai_ch), svd_ch, refvcf_ch, references_ch)
}
