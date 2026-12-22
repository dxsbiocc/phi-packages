process WSI_TILING {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ task.ext.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ? 'docker://ghcr.io/omicsagent/phi-computational-pathology:0.1.0' : 'ghcr.io/omicsagent/phi-computational-pathology:0.1.0') }"

    input:
    tuple val(meta), path(slide)
    path(tiler_script)
    val(tile_size_px)
    val(stride_px)
    val(level)
    val(mpp_override)
    val(min_tissue_frac)
    val(stain_norm)
    val(save_tiles)

    output:
    tuple val(meta), path("${prefix}.tiles.tsv")          , emit: tiles_tsv
    tuple val(meta), path("${prefix}.tiling_summary.json"), emit: summary_json
    tuple val(meta), path("${prefix}_tiles")              , emit: tiles_dir, optional: true
    path "versions.yml"                                   , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def stride_opt = (stride_px && stride_px != 0) ? "--stride-px ${stride_px}" : ''
    def mpp_opt = (mpp_override && mpp_override != 0) ? "--mpp ${mpp_override}" : ''
    def save_opt = save_tiles ? "--save-tiles-dir ${prefix}_tiles" : ''
    """
    python3 "${tiler_script}" \\
        --input "${slide}" \\
        --slide-id "${prefix}" \\
        --tile-size-px ${tile_size_px} \\
        ${stride_opt} \\
        --level ${level} \\
        ${mpp_opt} \\
        --min-tissue-frac ${min_tissue_frac} \\
        --stain-norm "${stain_norm}" \\
        ${save_opt} \\
        --out-tsv "${prefix}.tiles.tsv" \\
        --out-json "${prefix}.tiling_summary.json" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_tiling: 0.1.0
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def mk_tiles = save_tiles ? "mkdir -p ${prefix}_tiles" : ''
    """
    printf "slide_id\\ttile_id\\tx_px\\ty_px\\tx_um\\ty_um\\tlevel\\tdownsample\\ttissue_frac\\tblank_frac\\tblur_score\\tmean_r\\tmean_g\\tmean_b\\ttile_path\\n" > ${prefix}.tiles.tsv
    printf '{"slide_id":"%s","n_tiles_emitted":0,"status":"stub"}\\n' "${prefix}" > ${prefix}.tiling_summary.json
    ${mk_tiles}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        wsi_tiling: 0.1.0
    END_VERSIONS
    """
}
