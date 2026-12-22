process WSI_STAIN_FEATURES {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ task.ext.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ? 'docker://ghcr.io/omicsagent/phi-computational-pathology:0.1.0' : 'ghcr.io/omicsagent/phi-computational-pathology:0.1.0') }"

    input:
    tuple val(meta), path(tiles_tsv), path(tiles_dir)
    path(feature_script)
    val(hematoxylin_threshold)

    output:
    tuple val(meta), path("${prefix}.tile_features.tsv")    , emit: features_tsv
    tuple val(meta), path("${prefix}.tile_embeddings.npz")  , emit: embeddings_npz
    tuple val(meta), path("${prefix}.feature_summary.json") , emit: summary_json
    path "versions.yml"                                     , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python3 "${feature_script}" \\
        --tiles-tsv "${tiles_tsv}" \\
        --tiles-dir "${tiles_dir}" \\
        --slide-id "${prefix}" \\
        --hematoxylin-threshold "${hematoxylin_threshold}" \\
        --out-tsv "${prefix}.tile_features.tsv" \\
        --out-npz "${prefix}.tile_embeddings.npz" \\
        --out-json "${prefix}.feature_summary.json" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_stain_features: 0.1.0
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf "slide_id\\ttile_id\\thema_od_mean\\teosin_od_mean\\tnuclear_area_frac\\n" > "${prefix}.tile_features.tsv"
    python3 - "${prefix}.tile_embeddings.npz" << 'PY'
import sys
try:
    import numpy as np
    np.savez(sys.argv[1], tile_ids=np.array([]), embeddings=np.zeros((0, 10), dtype=np.float32))
except Exception:
    open(sys.argv[1], "wb").close()
PY
    printf '{"slide_id":"%s","n_tiles_extracted":0,"status":"stub"}\\n' "${prefix}" > "${prefix}.feature_summary.json"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_stain_features: 0.1.0
    END_VERSIONS
    """
}
