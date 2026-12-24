#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SRST2_SRST2 } from '../main.nf'

params.fastq_s = null
params.db = null
params.db_type = ""
params.args = ""
params.outdir = "results"

workflow {
    fastq_s_ch = Channel
        .fromFilePairs(params.fastq_s, size: -1)
        .map { sample, reads ->
            def is_se = reads instanceof List ? reads.size() == 1 : true
            [[id: sample, single_end: is_se], (is_se && reads instanceof List) ? reads[0] : reads]
        }
    db_ch = params.db ? Channel.fromPath(params.db, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    SRST2_SRST2(fastq_s_ch.combine(db_ch), params.db_type)
}
