#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GETORGANELLE_FROMREADS } from '../main.nf'

params.fastq = null
params.db = null
params.organelle_type = ""
params.args = ""
params.outdir = "results"

workflow {
    fastq_ch = Channel
        .fromFilePairs(params.fastq, size: -1)
        .map { sample, reads -> [[id: sample, single_end: reads instanceof List ? reads.size() == 1 : true], reads] }
    db_ch = Channel.value([
        params.organelle_type,
        params.db ? file(params.db, checkIfExists: true) : []
    ])

    GETORGANELLE_FROMREADS(fastq_ch, db_ch)
}
