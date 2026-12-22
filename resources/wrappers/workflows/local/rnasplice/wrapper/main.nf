#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/workflows/rnasplice.
// Follows docs/contracts/wrapper.md.

include { RNASPLICE } from '../main.nf'

params.id = null
params.gtf = null
params.bam_samplesheet = null
params.tx_tpm_cond1 = null
params.tx_tpm_cond2 = null
params.condition1_name = null
params.condition2_name = null
params.run_rmats = null
params.run_suppa = null
params.read_length = null
params.rmats_read_type = null
params.rmats_lib_type = null
params.rmats_variable_read_length = null
params.suppa_event_type = null
params.suppa_method = null
params.outdir = null

workflow {
    if (!params.gtf) {
        error "Parameter --gtf is required."
    }
    def run_id = params.id ?: 'rnasplice_run'
    ch_gtf = channel.of(tuple([id: run_id], file(params.gtf, checkIfExists: true)))

    ch_bams = params.bam_samplesheet
        ? channel.fromPath(params.bam_samplesheet, checkIfExists: true)
            .splitCsv(header: true)
            .map { row ->
                def meta = [id: row.sample]
                if (row.group) {
                    meta.group = row.group.toString().trim()
                }
                tuple(meta, file(row.bam, checkIfExists: true))
            }
        : channel.empty()

    ch_tx_cond1 = params.tx_tpm_cond1
        ? channel.of(tuple([id: run_id], file(params.tx_tpm_cond1, checkIfExists: true)))
        : channel.empty()

    ch_tx_cond2 = params.tx_tpm_cond2
        ? channel.of(tuple([id: run_id], file(params.tx_tpm_cond2, checkIfExists: true)))
        : channel.empty()

    if ((params.tx_tpm_cond1 != null) != (params.tx_tpm_cond2 != null)) {
        error "SUPPA2 requires both --tx_tpm_cond1 and --tx_tpm_cond2 to be provided together."
    }

    def do_rmats = (params.run_rmats?.toString()?.toLowerCase() != 'false') && (params.bam_samplesheet != null)
    def do_suppa = (params.run_suppa?.toString()?.toLowerCase() != 'false') && (params.tx_tpm_cond1 != null) && (params.tx_tpm_cond2 != null)

    if (!do_rmats && !do_suppa) {
        error "Neither rMATS nor SUPPA2 has inputs enabled; provide --bam_samplesheet (for rMATS) and/or both --tx_tpm_cond1 and --tx_tpm_cond2 (for SUPPA2)."
    }

    if (do_suppa && file(params.tx_tpm_cond1).name == file(params.tx_tpm_cond2).name) {
        error "SUPPA2 diffSplice requires distinct filenames for --tx_tpm_cond1 and --tx_tpm_cond2 (both named '${file(params.tx_tpm_cond1).name}')."
    }

    RNASPLICE(
        ch_gtf,
        ch_bams,
        ch_tx_cond1,
        ch_tx_cond2,
        do_rmats,
        do_suppa,
        params.read_length ?: 150,
        params.suppa_event_type ?: 'SE SS MX RI FL',
        params.suppa_method ?: 'empirical',
        params.condition1_name ?: 'cond1',
        params.condition2_name ?: 'cond2'
    )
}
