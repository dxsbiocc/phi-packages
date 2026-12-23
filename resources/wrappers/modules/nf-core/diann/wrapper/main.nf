#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/design/phi-wrapper-agent-composition-design.md section 1.
// Manually wired: the module's staging pattern is too exotic for the generator.
nextflow.enable.dsl = 2

include { DIANN } from '../main.nf'

params.ms_files = null
params.ms_file_names = null
params.fasta = null
params.library = null
params.quant = null
params.args = null
params.outdir = null

// The vendored module refuses -profile conda; use docker/singularity.
workflow {
    def ms = []
    if (params.ms_files) {
        def msTarget = file(params.ms_files, checkIfExists: true)
        if (msTarget.isDirectory() && !msTarget.name.toLowerCase().endsWith('.d')) {
            def children = (msTarget.listFiles() ?: []).findAll { !it.name.startsWith('.') }
            def msExts = ['.mzml', '.raw', '.wiff', '.dia', '.d']
            def matched = children.findAll { f ->
                def lower = f.name.toLowerCase()
                msExts.any { ext -> lower.endsWith(ext) } && (lower.endsWith('.d') ? f.isDirectory() : f.isFile())
            }
            ms = (matched ?: children.findAll { it.isFile() }).sort { it.name }.toList()
        } else {
            ms = [msTarget]
        }
        if (ms.isEmpty()) {
            error "No MS input files found under params.ms_files: ${params.ms_files}"
        }
    }
    def names = params.ms_file_names ? params.ms_file_names.tokenize(',')*.trim().findAll { it } : []
    def quant = []
    if (params.quant) {
        def qTarget = file(params.quant, checkIfExists: true)
        quant = qTarget.isDirectory()
            ? (qTarget.listFiles() ?: []).findAll { it.isFile() && !it.name.startsWith('.') }.sort { it.name }.toList()
            : [qTarget]
    }
    def rawArgs = (params.args ?: '').trim()
    if (!params.fasta && !params.library && !(rawArgs =~ /(?:^|\s)--(?:lib|fasta)(?:=|\s+)\S+/).find()) {
        error "DIANN requires either `fasta` (library-free mode) or `library` (spectral-library mode)."
    }
    if (ms.isEmpty() && names.isEmpty() && !params.fasta && !(rawArgs =~ /(?:^|\s)--(?:f|fasta)(?:=|\s+)\S+/).find()) {
        error "DIANN requires `ms_files` (or `ms_file_names` + `quant`), or `fasta` for in-silico spectral library prediction."
    }

    DIANN(Channel.value([
        [id: 'diann'], ms, names,
        params.fasta   ? file(params.fasta, checkIfExists: true)   : [],
        params.library ? file(params.library, checkIfExists: true) : [],
        quant
    ]))
}
