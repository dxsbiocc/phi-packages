#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SOMALIER_ANCESTRY } from '../main.nf'

params.query_somalier_files = null
params.labels_tsv = null
params.labelled_somalier_files = null
params.args = ""
params.outdir = "results"

workflow {
    query_somalier_files_ch = Channel
        .fromPath(params.query_somalier_files, checkIfExists: true)
        .collect()
        .map { files -> [[id: 'query'], files] }
    labels_tsv_ch = Channel
        .fromPath(params.labels_tsv, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    labelled_somalier_files_ch = params.labelled_somalier_files
        ? Channel.fromPath(params.labelled_somalier_files, checkIfExists: true).collect().map { files -> [files] }
        : Channel.value([[]])

    SOMALIER_ANCESTRY(query_somalier_files_ch, labels_tsv_ch.combine(labelled_somalier_files_ch).first())
}
