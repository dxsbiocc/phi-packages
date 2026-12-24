#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { ANGSD_DOSAF } from '../main.nf'

params.bams = null
params.bam_indices = null
params.reference_fasta = null
params.reference_fai = null
params.ancestral_fasta = null
params.ancestral_fai = null
params.error_file = null
params.inbreeding_coefficients = null
params.soapsnp_calibration = null
params.gl_model = ""
params.dosaf_mode = ""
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
    ancestral_ch = Channel.value([
        params.ancestral_fasta ? file(params.ancestral_fasta, checkIfExists: true) : [],
        params.ancestral_fai ? file(params.ancestral_fai, checkIfExists: true) : []
    ])
    error_file_ch = params.error_file ? Channel.fromPath(params.error_file, checkIfExists: true).first() : Channel.value([])
    inbreeding_coefficients_ch = params.inbreeding_coefficients ? Channel.fromPath(params.inbreeding_coefficients, checkIfExists: true).first() : Channel.value([])
    soapsnp_calibration_ch = params.soapsnp_calibration ? Channel.fromPath(params.soapsnp_calibration, checkIfExists: true).first() : Channel.value([])

    ANGSD_DOSAF(bams_ch.combine(bam_indices_ch), reference_ch, ancestral_ch, error_file_ch, inbreeding_coefficients_ch, soapsnp_calibration_ch, params.gl_model, params.dosaf_mode)
}
