#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { ENSEMBLVEP_VEP } from '../main.nf'

params.vcf = null
params.custom_extra_files = null
params.genome = ""
params.species = ""
params.cache_version = ""
params.cache = null
params.fasta = null
params.extra_files = null
params.gtf = null
params.gtf_tbi = null
params.args = ""
params.outdir = "results"

workflow {
    vcf_ch = Channel
        .fromPath(params.vcf, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    custom_extra_files_ch = params.custom_extra_files ? Channel.fromPath(params.custom_extra_files, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    cache_ch = params.cache ? Channel.fromPath(params.cache, checkIfExists: true).map { f -> [[id: f.simpleName], f] }.first() : Channel.value([[id: 'none'], []])
    fasta_ch = params.fasta ? Channel.fromPath(params.fasta, checkIfExists: true).map { f -> [[id: f.simpleName], f] }.first() : Channel.value([[id: 'none'], []])
    extra_files_ch = params.extra_files ? Channel.fromPath(params.extra_files, checkIfExists: true).first() : Channel.value([])
    gtf_ch = Channel.value([
        params.gtf ? file(params.gtf, checkIfExists: true) : [],
        params.gtf_tbi ? file(params.gtf_tbi, checkIfExists: true) : []
    ])

    ENSEMBLVEP_VEP(vcf_ch.combine(custom_extra_files_ch), params.genome, params.species, params.cache_version, cache_ch, fasta_ch, extra_files_ch, gtf_ch)
}
