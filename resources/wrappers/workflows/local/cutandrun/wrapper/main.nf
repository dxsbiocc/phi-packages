#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/workflows/cutandrun.
// Follows docs/contracts/wrapper.md.

include { CUTANDRUN } from '../main.nf'

params.samplesheet = null
params.bowtie2_index = null
params.fasta = null
params.caller = null
params.seacr_threshold = null
params.seacr_mode = null
params.seacr_norm = null
params.macs2_gsize = null
params.macs2_broad = null
params.min_mapq = null
params.run_align = null
params.outdir = null

workflow {
    if (!params.samplesheet) {
        error "Parameter --samplesheet is required."
    }
    def caller_val = params.caller ?: 'seacr'
    if (!(caller_val in ['seacr', 'macs3', 'macs2', 'both'])) {
        error "Invalid --caller '${caller_val}'. Must be one of: seacr, macs3, macs2, both."
    }

    ch_rows_split = channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .multiMap { row ->
            reads: row
            seacr: row
            macs2: row
        }

    ch_reads = ch_rows_split.reads
        .filter { row -> row.fastq_1 }
        .map { row ->
            def single_end = (row.single_end?.toString()?.toLowerCase() == 'true') || !row.fastq_2
            def meta = [id: row.sample, single_end: single_end]
            if (row.control) {
                meta.control = row.control.toString().trim()
            }
            def reads = single_end
                ? file(row.fastq_1, checkIfExists: true)
                : [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]
            tuple(meta, reads)
        }

    ch_seacr = ch_rows_split.seacr
        .filter { row -> row.bedgraph }
        .map { row ->
            def ctrl = row.ctrl_bedgraph ? file(row.ctrl_bedgraph, checkIfExists: true) : []
            def meta = [id: row.sample, has_ctrl: ctrl != []]
            tuple(meta, file(row.bedgraph, checkIfExists: true), ctrl)
        }

    ch_macs2 = ch_rows_split.macs2
        .filter { row -> row.bam }
        .map { row ->
            def single_end = (row.single_end?.toString()?.toLowerCase() == 'true')
            def meta = [id: row.sample, single_end: single_end]
            def ctrl = row.ctrl_bam ? file(row.ctrl_bam, checkIfExists: true) : []
            tuple(meta, file(row.bam, checkIfExists: true), ctrl)
        }

    ch_index = params.bowtie2_index
        ? channel.of(tuple([id: 'index'], file(params.bowtie2_index, checkIfExists: true)))
        : channel.empty()

    ch_fasta = params.fasta
        ? channel.of(tuple([id: 'fasta'], file(params.fasta, checkIfExists: true)))
        : channel.of(tuple([id: 'none'], []))

    def want_align = (params.run_align?.toString()?.toLowerCase() == 'true')
    if (want_align && !params.bowtie2_index) {
        error "run_align=true requires --bowtie2_index to be provided."
    }
    def do_align = want_align && (params.bowtie2_index != null)

    CUTANDRUN(
        ch_reads,
        ch_index,
        ch_fasta,
        ch_seacr,
        ch_macs2,
        caller_val,
        params.seacr_threshold ?: 0.01,
        params.macs2_gsize ?: 'hs',
        do_align
    )
}
