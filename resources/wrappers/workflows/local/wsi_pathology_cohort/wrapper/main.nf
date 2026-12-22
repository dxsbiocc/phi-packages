#!/usr/bin/env nextflow
// Agent-facing wrapper adapter for local/workflows/wsi_pathology_cohort.
// Follows docs/contracts/wrapper.md.

include { WSI_PATHOLOGY_COHORT } from '../main.nf'

params.slidesheet = null
params.tile_size_px = null
params.stride_px = null
params.level = null
params.mpp = null
params.min_tissue_frac = null
params.stain_norm = null
params.hematoxylin_threshold = null
params.outdir = null

workflow {
    if (!params.slidesheet) {
        error "Parameter --slidesheet is required (CSV/TSV with slide_id and file_path columns)"
    }
    if (!params.outdir) {
        error "Parameter --outdir is required"
    }

    def tile_size = (params.tile_size_px != null ? params.tile_size_px : 256) as Integer
    if (tile_size < 32) {
        error "Parameter --tile_size_px must be >= 32 (got ${tile_size})"
    }
    def stride = (params.stride_px != null ? params.stride_px : 0) as Integer
    if (stride < 0) {
        error "Parameter --stride_px must be >= 0 (got ${stride})"
    }
    def pyr_level = (params.level != null ? params.level : 0) as Integer
    if (pyr_level < 0) {
        error "Parameter --level must be >= 0 (got ${pyr_level})"
    }
    def global_mpp = (params.mpp != null ? params.mpp : 0) as Double
    if (global_mpp.isNaN() || global_mpp.isInfinite() || global_mpp < 0.0) {
        error "Parameter --mpp must be a finite number >= 0 (got ${global_mpp})"
    }
    def min_tf = (params.min_tissue_frac != null ? params.min_tissue_frac : 0.10) as Double
    if (min_tf.isNaN() || min_tf.isInfinite() || min_tf < 0.0 || min_tf > 1.0) {
        error "Parameter --min_tissue_frac must be in [0, 1] (got ${min_tf})"
    }
    def stain_norm_val = params.stain_norm ?: 'none'
    if (!(stain_norm_val in ['none', 'reinhard'])) {
        error "Parameter --stain_norm must be 'none' or 'reinhard' (got ${stain_norm_val})"
    }
    def h_thresh = (params.hematoxylin_threshold != null ? params.hematoxylin_threshold : 0.25) as Double
    if (h_thresh.isNaN() || h_thresh.isInfinite() || h_thresh <= 0.0) {
        error "Parameter --hematoxylin_threshold must be a finite number > 0 (got ${h_thresh})"
    }

    def sheet_file = file(params.slidesheet, checkIfExists: true)
    def sheet_name_lower = sheet_file.name.toLowerCase()
    def sep = (sheet_name_lower.endsWith('.tsv') || sheet_name_lower.endsWith('.txt')) ? '\t' : ','

    def tiler_script   = file("${projectDir}/../../../../modules/local/wsi_tiling/bin/tile_wsi.py", checkIfExists: true)
    def feature_script = file("${projectDir}/../../../../modules/local/wsi_stain_features/bin/extract_tile_features.py", checkIfExists: true)
    def agg_script     = file("${projectDir}/../bin/aggregate_cohort_summaries.py", checkIfExists: true)

    def seen_ids = Collections.synchronizedSet(new HashSet<String>())
    ch_slides = Channel
        .fromPath(sheet_file)
        .splitCsv(header: true, sep: sep, strip: true)
        .map { row ->
            def raw_path = row.file_path ?: row.slide_path ?: row.path
            if (!raw_path) {
                error "Slidesheet row missing file_path/slide_path column: ${row}"
            }
            def slide_file = file(raw_path, checkIfExists: true)
            def sid = (row.slide_id ?: slide_file.baseName).toString().trim()
            if (!sid || sid.contains('/') || sid.contains('\\') || sid.contains('..') || (sid =~ /\s/)) {
                error "Unsafe, whitespace-containing, or empty slide_id in slidesheet: ${sid}"
            }
            if (!seen_ids.add(sid)) {
                error "Duplicate slide_id '${sid}' in slidesheet: ${sheet_file}"
            }
            def mpp_val = (row.mpp && row.mpp.toString().trim() != '') ? (row.mpp as Double) : global_mpp
            if (mpp_val.isNaN() || mpp_val.isInfinite() || mpp_val < 0.0) {
                error "Invalid mpp value for slide '${sid}': ${mpp_val}"
            }
            def meta = [id: sid, patient_id: (row.patient_id ?: row.case_id ?: '').toString().trim()]
            tuple(meta, slide_file, mpp_val)
        }

    WSI_PATHOLOGY_COHORT(
        ch_slides,
        sheet_file,
        tiler_script,
        feature_script,
        agg_script,
        tile_size,
        stride,
        pyr_level,
        min_tf,
        stain_norm_val,
        h_thresh
    )
}
