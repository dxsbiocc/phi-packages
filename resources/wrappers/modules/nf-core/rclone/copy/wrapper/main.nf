#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { RCLONE_COPY } from '../main.nf'

params.filter_file = null
params.source_path = ""
params.destination_path = ""
params.rclone_config = null
params.args = ""
params.outdir = "results"

workflow {
    filter_file_ch = Channel
        .fromPath(params.filter_file, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.source_path, params.destination_path, f] }
    rclone_config_ch = Channel.fromPath(params.rclone_config, checkIfExists: true)

    RCLONE_COPY(filter_file_ch, rclone_config_ch)
}
