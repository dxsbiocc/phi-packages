#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/modules/wsi_stain_features.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { WSI_STAIN_FEATURES } from '../main.nf'

params.tiles_tsv = null
params.tiles_dir = null
params.slide_id = null
params.hematoxylin_threshold = 0.25
params.outdir = null

workflow {
    if (!params.tiles_tsv) {
        error "Parameter --tiles_tsv is required"
    }
    if (!params.tiles_dir) {
        error "Parameter --tiles_dir is required"
    }
    if (!params.outdir) {
        error "Parameter --outdir is required"
    }

    def h_thresh = params.hematoxylin_threshold as Double
    if (h_thresh.isNaN() || h_thresh.isInfinite() || h_thresh <= 0.0) {
        error "Parameter --hematoxylin_threshold must be a finite number > 0 (got ${params.hematoxylin_threshold})"
    }

    def tiles_tsv_file = file(params.tiles_tsv, checkIfExists: true)
    def tiles_dir_file = file(params.tiles_dir, checkIfExists: true)
    def feature_script = file("${projectDir}/../bin/extract_tile_features.py", checkIfExists: true)
    def sid = (params.slide_id ?: tiles_tsv_file.baseName.replaceFirst(/\.tiles$/, '')).toString()
    if (sid.contains('/') || sid.contains('\\') || sid.contains('..')) {
        error "Parameter --slide_id must not contain path separators or traversal sequences (got ${sid})"
    }

    WSI_STAIN_FEATURES(
        Channel.value([[id: sid], tiles_tsv_file, tiles_dir_file]),
        feature_script,
        h_thresh
    )
}
