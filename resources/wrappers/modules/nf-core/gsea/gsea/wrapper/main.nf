#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GSEA_GSEA } from '../main.nf'

params.gct = null
params.cls = null
params.gene_sets = null
params.reference = ""
params.target = ""
params.chip = null
params.args = ""
params.outdir = "results"

workflow {
    gct_ch = Channel
        .fromPath(params.gct, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    cls_ch = params.cls ? Channel.fromPath(params.cls, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    gene_sets_ch = params.gene_sets ? Channel.fromPath(params.gene_sets, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    chip_ch = params.chip ? Channel.fromPath(params.chip, checkIfExists: true).map { f -> [[id: f.simpleName], f] } : Channel.value([[id: 'none'], []])

    GSEA_GSEA(gct_ch.combine(cls_ch).combine(gene_sets_ch), Channel.value([params.reference, params.target]), chip_ch.first())
}
