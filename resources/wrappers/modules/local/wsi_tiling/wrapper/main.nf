#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/modules/wsi_tiling.
// Follows docs/contracts/wrapper.md.
nextflow.enable.dsl = 2

include { WSI_TILING } from '../main.nf'

params.slide = null
params.slide_id = null
params.tile_size_px = 256
params.stride_px = 0
params.level = 0
params.mpp = 0
params.min_tissue_frac = 0.10
params.stain_norm = 'none'
params.save_tiles = false
params.outdir = null

workflow {
    if (!params.slide) {
        error "Parameter --slide is required"
    }
    if (!params.outdir) {
        error "Parameter --outdir is required"
    }

    def slide_file = file(params.slide, checkIfExists: true)
    def tiler_script = file("${projectDir}/../bin/tile_wsi.py", checkIfExists: true)
    def sid = params.slide_id ?: slide_file.baseName

    WSI_TILING(
        Channel.value([[id: sid], slide_file]),
        tiler_script,
        params.tile_size_px,
        params.stride_px ?: 0,
        params.level,
        params.mpp ?: 0,
        params.min_tissue_frac,
        params.stain_norm,
        params.save_tiles
    )
}
