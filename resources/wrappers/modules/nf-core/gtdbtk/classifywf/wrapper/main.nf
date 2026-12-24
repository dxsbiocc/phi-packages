#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { GTDBTK_CLASSIFYWF } from '../main.nf'

params.bins = null
params.db = null
params.db_name = ""
params.use_pplacer_scratch_dir = false
params.args = ""
params.outdir = "results"

workflow {
    bins_ch = Channel
        .fromPath(params.bins, checkIfExists: true)
        .collect()
        .map { files -> [[id: 'input'], files] }
    db_ch = Channel.value([
        params.db_name,
        params.db ? file(params.db, checkIfExists: true) : []
    ])

    GTDBTK_CLASSIFYWF(bins_ch, db_ch, params.use_pplacer_scratch_dir)
}
