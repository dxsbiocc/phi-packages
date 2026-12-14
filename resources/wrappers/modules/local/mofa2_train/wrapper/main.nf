#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/modules/mofa2-train.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { MOFA2_TRAIN } from '../main.nf'

params.views_sheet = null
params.metadata = null
params.sample_col = 'sample'
params.group_col = null
params.num_factors = 10
params.convergence_mode = 'medium'
params.maxiter = 1000
params.scale_views = true
params.scale_groups = false
params.gpu_mode = false
params.seed = 42
params.args = null
params.outdir = null

workflow {
    def sheet_file = file(params.views_sheet, checkIfExists: true)
    def sheet_dir = sheet_file.parent
    def sep = sheet_file.name.toLowerCase().endsWith('.csv') ? ',' : '\t'
    def lines = sheet_file.readLines().findAll { it.trim() }
    def header = lines[0].split(sep).collect { it.trim().toLowerCase() }
    def path_idx = header.indexOf('path')
    def staged_views = []
    if (path_idx >= 0 && lines.size() > 1) {
        lines[1..-1].each { ln ->
            def cols = ln.split(sep)
            if (cols.size() > path_idx) {
                def raw_path = cols[path_idx].trim()
                def f = file(raw_path)
                if (!f.exists()) {
                    f = file("${sheet_dir}/${raw_path}", checkIfExists: true)
                }
                staged_views << f
            }
        }
    }

    MOFA2_TRAIN(
        Channel.value([[id: 'mofa2'], sheet_file]),
        staged_views,
        params.metadata ? file(params.metadata, checkIfExists: true) : [],
        params.sample_col ?: 'sample',
        params.group_col ?: '',
        params.num_factors ?: 10,
        params.convergence_mode ?: 'medium',
        params.maxiter ?: 1000,
        params.scale_views != null ? params.scale_views : true,
        params.scale_groups ?: false,
        params.gpu_mode ?: false,
        params.seed ?: 42
    )
}
