#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { TAXONKIT_LINEAGE } from '../main.nf'

params.taxidfile = null
params.taxid = ""
params.taxdb = null
params.args = ""
params.outdir = "results"

workflow {
    taxidfile_ch = Channel
        .fromPath(params.taxidfile, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.taxid, f] }
    taxdb_ch = params.taxdb ? Channel.fromPath(params.taxdb, checkIfExists: true).first() : Channel.value([])

    TAXONKIT_LINEAGE(taxidfile_ch, taxdb_ch)
}
