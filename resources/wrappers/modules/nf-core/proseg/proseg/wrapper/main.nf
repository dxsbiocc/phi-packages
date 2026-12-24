#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { PROSEG } from '../main.nf'

params.transcripts = null
params.mode = ""
params.transcript_metadata_fmt = ""
params.cell_metadata_fmt = ""
params.expected_counts_fmt = ""
params.args = ""
params.outdir = "results"

workflow {
    transcripts_ch = Channel
        .fromPath(params.transcripts, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }

    PROSEG(transcripts_ch, params.mode, Channel.value([params.transcript_metadata_fmt, params.cell_metadata_fmt, params.expected_counts_fmt]))
}
