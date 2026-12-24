#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { DEACON_INDEXINTERSECT } from '../main.nf'

params.indices = null
params.args = ""
params.outdir = "results"

workflow {
    indices_ch = Channel
        .fromPath(params.indices, checkIfExists: true)
        .collect()
        .map { files -> [[id: 'intersect'], files] }

    DEACON_INDEXINTERSECT(indices_ch)
}
