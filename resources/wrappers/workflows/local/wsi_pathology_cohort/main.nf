#!/usr/bin/env nextflow

include { WSI_TILING }         from '../../../modules/local/wsi_tiling/main.nf'
include { WSI_STAIN_FEATURES } from '../../../modules/local/wsi_stain_features/main.nf'

process COHORT_AGGREGATE_SUMMARIES {
    tag "cohort"
    label 'process_low'

    conda "conda-forge::python=3.12"
    container "${ task.ext.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ? 'docker://docker.io/library/python:3.12-slim' : 'docker.io/library/python:3.12-slim') }"

    input:
    path(tiling_jsons, stageAs: 'tiling_jsons/*')
    path(feature_jsons, stageAs: 'feature_jsons/*')
    path(feature_tsvs, stageAs: 'feature_tsvs/*')
    path(slidesheet)
    path(agg_script)

    output:
    path("cohort_summary.tsv")        , emit: cohort_summary_tsv
    path("cohort_tile_features.tsv")  , emit: cohort_tile_features_tsv
    path("cohort_manifest.json")      , emit: cohort_manifest_json
    path("versions.yml")              , emit: versions, topic: versions

    script:
    """
    python3 "${agg_script}" \\
        --tiling-jsons ${tiling_jsons} \\
        --feature-jsons ${feature_jsons} \\
        --feature-tsvs ${feature_tsvs} \\
        --slidesheet "${slidesheet}" \\
        --out-summary-tsv cohort_summary.tsv \\
        --out-cohort-tiles-tsv cohort_tile_features.tsv \\
        --out-manifest-json cohort_manifest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_pathology_cohort: 0.1.0
    END_VERSIONS
    """

    stub:
    """
    printf "slide_id\\tpatient_id\\tn_tiles_emitted\\tn_tiles_extracted\\n" > cohort_summary.tsv
    printf "slide_id\\ttile_id\\thema_od_mean\\teosin_od_mean\\tnuclear_area_frac\\n" > cohort_tile_features.tsv
    printf '{"status":"stub","n_slides":0,"n_total_tiles_merged":0}\\n' > cohort_manifest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_pathology_cohort: 0.1.0
    END_VERSIONS
    """
}

workflow WSI_PATHOLOGY_COHORT {
    take:
    ch_slides              // channel: [ val(meta), path(slide), val(mpp_override) ]
    slidesheet_file        // path: slidesheet CSV/TSV
    tiler_script           // path: tile_wsi.py
    feature_script         // path: extract_tile_features.py
    agg_script             // path: aggregate_cohort_summaries.py
    tile_size_px           // val
    stride_px              // val
    level                  // val
    min_tissue_frac        // val
    stain_norm             // val
    hematoxylin_threshold  // val

    main:
    // Use multiMap so meta/slide and per-slide mpp_override stay strictly synchronized
    ch_split = ch_slides.multiMap { meta, slide, mpp_val ->
        slide_in: tuple(meta, slide)
        mpp_in:   mpp_val
    }

    WSI_TILING(
        ch_split.slide_in,
        tiler_script,
        tile_size_px,
        stride_px,
        level,
        ch_split.mpp_in,
        min_tissue_frac,
        stain_norm,
        true
    )

    ch_stain_in = WSI_TILING.out.tiles_tsv
        .map { meta, tsv -> tuple(meta.id, meta, tsv) }
        .join(
            WSI_TILING.out.tiles_dir.map { meta, tdir -> tuple(meta.id, tdir) },
            by: 0
        )
        .map { id, meta, tsv, tdir -> tuple(meta, tsv, tdir) }

    WSI_STAIN_FEATURES(
        ch_stain_in,
        feature_script,
        hematoxylin_threshold
    )

    COHORT_AGGREGATE_SUMMARIES(
        WSI_TILING.out.summary_json.map { meta, f -> f }.collect(),
        WSI_STAIN_FEATURES.out.summary_json.map { meta, f -> f }.collect(),
        WSI_STAIN_FEATURES.out.features_tsv.map { meta, f -> f }.collect(),
        slidesheet_file,
        agg_script
    )

    emit:
    cohort_summary_tsv       = COHORT_AGGREGATE_SUMMARIES.out.cohort_summary_tsv
    cohort_tile_features_tsv = COHORT_AGGREGATE_SUMMARIES.out.cohort_tile_features_tsv
    cohort_manifest_json     = COHORT_AGGREGATE_SUMMARIES.out.cohort_manifest_json
    slide_features_tsv       = WSI_STAIN_FEATURES.out.features_tsv
    slide_embeddings_npz     = WSI_STAIN_FEATURES.out.embeddings_npz
    versions                 = COHORT_AGGREGATE_SUMMARIES.out.versions
}
