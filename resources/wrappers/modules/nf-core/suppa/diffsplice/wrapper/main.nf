#!/usr/bin/env nextflow
// Thin agent-facing adapter over the vendored module at ../main.nf.
// See docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { SUPPA_DIFFSPLICE } from '../main.nf'

params.events = null
params.expression1 = null
params.psi1 = null
params.condition1 = ""
params.expression2 = null
params.psi2 = null
params.condition2 = ""
params.method = ""
params.local_area = ""
params.lower_bound_delta_psi = ""
params.is_paired = false
params.gene_correction = false
params.multi_testing_correction_alpha = ""
params.save_tpm_events = false
params.combination_analysis = false
params.use_median_delta_psi = false
params.tpm_threshold = ""
params.nan_tpm_threshold = ""
params.args = ""
params.outdir = "results"

workflow {
    events_ch = Channel
        .fromPath(params.events, checkIfExists: true)
        .map { f -> [[id: f.simpleName], f] }
    expression1_ch = Channel
        .fromPath(params.expression1, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.condition1, f] }
    psi1_ch = params.psi1 ? Channel.fromPath(params.psi1, checkIfExists: true).map { f -> [f] } : Channel.value([[]])
    expression2_ch = Channel
        .fromPath(params.expression2, checkIfExists: true)
        .map { f -> [[id: f.simpleName], params.condition2, f] }
    psi2_ch = params.psi2 ? Channel.fromPath(params.psi2, checkIfExists: true).map { f -> [f] } : Channel.value([[]])

    SUPPA_DIFFSPLICE(
        events_ch,
        expression1_ch.combine(psi1_ch).first(),
        expression2_ch.combine(psi2_ch).first(),
        params.method,
        params.local_area,
        params.lower_bound_delta_psi,
        params.is_paired,
        params.gene_correction,
        params.multi_testing_correction_alpha,
        params.save_tpm_events,
        params.combination_analysis,
        params.use_median_delta_psi,
        params.tpm_threshold,
        params.nan_tpm_threshold
    )
}
