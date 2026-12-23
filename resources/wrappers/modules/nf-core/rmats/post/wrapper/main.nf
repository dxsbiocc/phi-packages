#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { RMATS_POST } from '../main.nf'

params.bams_cond1 = null
params.bams_cond2 = null
params.rmats_prep_files = null
params.reference_gtf = null
params.read_length = null
params.args = ""
params.outdir = "results"

def resolveBamList(rawPath) {
    def target = file(rawPath, checkIfExists: true)
    if (target.isDirectory()) {
        def bams = (target.listFiles() ?: [])
            .findAll { it.isFile() && !it.name.startsWith('.') && it.name.endsWith('.bam') }
            .sort { it.name }
            .toList()
        if (bams.isEmpty()) {
            error "No .bam files found in directory: ${rawPath}"
        }
        return bams
    }
    return [target]
}

workflow {
    def b1 = resolveBamList(params.bams_cond1)
    def b2 = resolveBamList(params.bams_cond2)
    def prepTarget = file(params.rmats_prep_files, checkIfExists: true)
    def prepFiles = prepTarget.isDirectory()
        ? (prepTarget.listFiles() ?: []).findAll { it.isFile() && !it.name.startsWith('.') && it.name.endsWith('.rmats') }.sort { it.name }.toList()
        : [prepTarget]
    if (prepFiles.isEmpty()) {
        error "No .rmats files found under params.rmats_prep_files: ${params.rmats_prep_files}"
    }
    def gtf = file(params.reference_gtf, checkIfExists: true)

    RMATS_POST(
        Channel.value([[id: 'rmats'], b1, b2, prepFiles]),
        Channel.value([[id: gtf.simpleName], gtf]),
        params.read_length
    )
}
