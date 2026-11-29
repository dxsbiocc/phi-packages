#!/usr/bin/env nextflow
// Thin agent-facing adapter over the local reference_genome_fetch module at ../main.nf.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { REFERENCE_GENOME_FETCH } from '../main.nf'

params.id              = ''
params.preset          = 'hg38'
params.ncbi_query      = ''
params.chr_style       = 'auto'
params.assembly_source = 'refseq_preferred'
params.primary_only    = true
params.local_archive   = null
params.outdir          = 'results/reference_genome'

workflow {
    def runId = params.id ?: (params.ncbi_query ?: params.preset ?: 'reference')
    def archiveFile = params.local_archive ? file(params.local_archive, checkIfExists: true) : []

    ch_input = Channel.of(
        tuple(
            [id: runId.toString()],
            archiveFile
        )
    )

    REFERENCE_GENOME_FETCH(
        ch_input,
        params.preset ?: 'hg38',
        params.ncbi_query ?: '',
        params.chr_style ?: 'auto',
        params.assembly_source ?: 'refseq_preferred',
        params.primary_only != null ? params.primary_only : true
    )
}
