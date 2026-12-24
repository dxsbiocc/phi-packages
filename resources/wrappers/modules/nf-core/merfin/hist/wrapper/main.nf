#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { MERFIN_HIST } from '../main.nf'

params.fasta_assembly = null
params.meryl_db_reads = null
params.lookup_table = null
params.seqmers = null
params.peak = ""
params.args = ""
params.outdir = "results"

workflow {
    fasta_assembly_ch = Channel
        .fromPath(params.fasta_assembly, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    meryl_db_reads_ch = Channel
        .fromPath(params.meryl_db_reads, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    lookup_table_ch = params.lookup_table ? Channel.fromPath(params.lookup_table, checkIfExists: true).first() : Channel.value([])
    seqmers_ch = params.seqmers ? Channel.fromPath(params.seqmers, checkIfExists: true).first() : Channel.value([])

    MERFIN_HIST(fasta_assembly_ch, meryl_db_reads_ch.first(), lookup_table_ch, seqmers_ch, params.peak)
}
