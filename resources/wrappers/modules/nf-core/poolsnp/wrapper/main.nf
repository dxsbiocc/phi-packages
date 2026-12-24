#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { POOLSNP } from '../main.nf'

params.mpileup = null
params.reference = null
params.max_cov_file = null
params.max_cov = ""
params.args = ""
params.outdir = "results"

workflow {
    mpileup_ch = Channel
        .fromPath(params.mpileup, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    reference_ch = Channel
        .fromPath(params.reference, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    max_cov_file_ch = Channel
        .fromPath(params.max_cov_file, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.max_cov, f] }

    POOLSNP(mpileup_ch, reference_ch.first(), max_cov_file_ch.first())
}
