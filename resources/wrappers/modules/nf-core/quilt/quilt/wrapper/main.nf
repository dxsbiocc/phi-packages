#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { QUILT_QUILT } from '../main.nf'

params.bams = null
params.bais = null
params.bamlist = null
params.samplename = null
params.reference_haplotype_file = null
params.reference_legend_file = null
params.posfile = null
params.phasefile = null
params.genfile = null
params.genetic_map = null
params.chr = ""
params.regions_start = ""
params.regions_end = ""
params.ngen = ""
params.buffer = ""
params.fasta = null
params.fasta_fai = null
params.args = ""
params.outdir = "results"

workflow {
    bams_ch = Channel
        .fromPath(params.bams, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    bais_ch = params.bais ? Channel.fromPath(params.bais, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    bamlist_ch = params.bamlist ? Channel.fromPath(params.bamlist, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    samplename_ch = params.samplename ? Channel.fromPath(params.samplename, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    reference_haplotype_file_ch = params.reference_haplotype_file ? Channel.fromPath(params.reference_haplotype_file, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    reference_legend_file_ch = params.reference_legend_file ? Channel.fromPath(params.reference_legend_file, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    posfile_ch = params.posfile ? Channel.fromPath(params.posfile, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    phasefile_ch = params.phasefile ? Channel.fromPath(params.phasefile, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    genfile_ch = params.genfile ? Channel.fromPath(params.genfile, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    genetic_map_ch = params.genetic_map ? Channel.fromPath(params.genetic_map, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    fasta_ch = params.fasta ? Channel.fromPath(params.fasta, checkIfExists: true).map { f -> [[id: f.simpleName], f] } : Channel.value([[id: 'ref'], []])
    fasta_fai_ch = params.fasta_fai ? Channel.fromPath(params.fasta_fai, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    main_ch = bams_ch
        .combine(bais_ch)
        .combine(bamlist_ch)
        .combine(samplename_ch)
        .combine(reference_haplotype_file_ch)
        .combine(reference_legend_file_ch)
        .combine(posfile_ch)
        .combine(phasefile_ch)
        .combine(genfile_ch)
        .map { t -> t + [params.chr, params.regions_start, params.regions_end, params.ngen, params.buffer] }
        .combine(genetic_map_ch)

    QUILT_QUILT(main_ch, fasta_ch.combine(fasta_fai_ch).first())
}
