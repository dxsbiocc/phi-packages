#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { ANGSD_SOAPSNPCALIBRATION } from '../main.nf'

params.bams = null
params.bam_indices = null
params.reference_fasta = null
params.reference_fai = null
params.args = ""
params.outdir = "results"

workflow {
    bams_ch = Channel
        .fromPath(params.bams, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    bam_indices_ch = params.bam_indices ? Channel.fromPath(params.bam_indices, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    reference_ch = Channel.value([
        params.reference_fasta ? file(params.reference_fasta, checkIfExists: true) : [],
        params.reference_fai ? file(params.reference_fai, checkIfExists: true) : []
    ])

    ANGSD_SOAPSNPCALIBRATION(bams_ch.combine(bam_indices_ch), reference_ch)
}
