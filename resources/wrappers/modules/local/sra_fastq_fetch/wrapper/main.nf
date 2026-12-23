#!/usr/bin/env nextflow
// Thin agent-facing adapter over the local sra_fastq_fetch module at ../main.nf.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SRA_FASTQ_FETCH } from '../main.nf'

params.id                = ''
params.accessions        = ''
params.accessions_file   = null
params.target_pipeline   = 'generic'
params.strandedness      = 'auto'
params.sample_id_by      = 'sample'
params.path_mode         = 'absolute'
params.source_priority   = 'ena_first'
params.max_concurrent    = 2
params.threads           = 4
params.include_technical = true
params.verify_gzip       = true
params.max_retries       = 5
params.existing_dir      = null
params.publish_mode      = 'symlink'
params.outdir            = 'results/sra_fastq'

workflow {
    def firstAccession = params.accessions ? (params.accessions.toString().tokenize(' \t\r\n,;')[0] ?: '') : ''
    def runId = params.id ?: (firstAccession ?: 'sra_fastq')
    def accFile = params.accessions_file ? file(params.accessions_file, checkIfExists: true) : []
    def existDir = params.existing_dir ? file(params.existing_dir, checkIfExists: true) : []
    def publishedDir = file(params.outdir).toAbsolutePath().toString()

    ch_input = Channel.of(
        tuple(
            [id: runId.toString()],
            accFile,
            existDir
        )
    )

    SRA_FASTQ_FETCH(
        ch_input,
        params.accessions ?: '',
        params.source_priority ?: 'ena_first',
        params.max_concurrent != null ? params.max_concurrent : 2,
        params.threads != null ? params.threads : 4,
        params.include_technical != null ? params.include_technical : true,
        params.verify_gzip != null ? params.verify_gzip : true,
        params.max_retries != null ? params.max_retries : 5,
        params.target_pipeline ?: 'generic',
        params.strandedness ?: 'auto',
        params.sample_id_by ?: 'sample',
        params.path_mode ?: 'absolute',
        publishedDir
    )
}
