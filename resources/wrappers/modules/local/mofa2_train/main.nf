process MOFA2_TRAIN {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mofapy2:0.7.1--pyhdfd78af_0' :
        'quay.io/biocontainers/mofapy2:0.7.1--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(views_sheet)
    path(view_files)
    path(metadata)
    val(sample_col)
    val(group_col)
    val(num_factors)
    val(convergence_mode)
    val(maxiter)
    val(scale_views)
    val(scale_groups)
    val(gpu_mode)
    val(seed)

    output:
    tuple val(meta), path("${prefix}.mofa2.hdf5")             , emit: model_hdf5
    tuple val(meta), path("${prefix}.factors.tsv")            , emit: factors_tsv
    tuple val(meta), path("${prefix}.variance_explained.tsv") , emit: variance_tsv
    tuple val(meta), path("${prefix}.run_summary.json")       , emit: summary_json
    path "versions.yml"                                       , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def meta_opt = metadata ? "--metadata ${metadata} --sample_col '${sample_col}'" : ''
    def grp_opt = group_col ? "--group_col '${group_col}'" : ''
    def sv_opt = scale_views ? '--scale_views' : ''
    def sg_opt = scale_groups ? '--scale_groups' : ''
    def gpu_opt = gpu_mode ? '--gpu_mode' : ''
    """
    python3 "${moduleDir}/bin/run_mofa2_train.py" \\
        --views_sheet ${views_sheet} \\
        ${meta_opt} \\
        ${grp_opt} \\
        --num_factors ${num_factors} \\
        --convergence_mode ${convergence_mode} \\
        --maxiter ${maxiter} \\
        ${sv_opt} \\
        ${sg_opt} \\
        ${gpu_opt} \\
        --seed ${seed} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        mofapy2: \$(python3 -c "import mofapy2; print(getattr(mofapy2, '__version__', '0.7.1'))")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mofa2.hdf5
    printf "sample\\tgroup\\tFactor1\\n" > ${prefix}.factors.tsv
    printf "group\\tview\\tfactor\\tr2_pct\\n" > ${prefix}.variance_explained.tsv
    printf '{"model_hdf5":"%s.mofa2.hdf5"}\\n' "${prefix}" > ${prefix}.run_summary.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        mofapy2: 0.7.1
    END_VERSIONS
    """
}
