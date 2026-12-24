#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { FCSGX_RUNGX } from '../main.nf'

params.fasta = null
params.taxid = ""
params.gxdb = null
params.ramdisk_path = ""
params.args = ""
params.outdir = "results"

workflow {
    fasta_ch = Channel
        .fromPath(params.fasta, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.taxid, f] }
    gxdb_ch = params.gxdb ? Channel.fromPath(params.gxdb, checkIfExists: true).first() : Channel.value([])

    FCSGX_RUNGX(fasta_ch, gxdb_ch, params.ramdisk_path)
}
