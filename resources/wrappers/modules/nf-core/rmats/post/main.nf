process RMATS_POST {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/rmats:4.3.0--py311hf2f0b74_5'
        : 'quay.io/biocontainers/rmats:4.3.0--py311hf2f0b74_5'}"

    input:
    // Stage BAMs at workdir root so filenames match the basenames recorded by RMATS_PREP inside *.rmats
    tuple val(meta), path(bams_cond1), path(bams_cond2), path(rmats_prep_files, stageAs: 'rmats_tmp/*')
    tuple val(meta2), path(reference_gtf)
    val read_length

    output:
    tuple val(meta), path("${prefix}_rmats_post/*.MATS.JC.txt")  , emit: mats_jc
    tuple val(meta), path("${prefix}_rmats_post/*.MATS.JCEC.txt"), emit: mats_jcec
    tuple val(meta), path("${prefix}_rmats_post/summary.txt")    , emit: summary, optional: true
    tuple val("${task.process}"), val('rmats'), eval('rmats.py --version | sed -e "s/v//g"'), emit: versions_rmats, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def b1_list = (bams_cond1 instanceof List ? bams_cond1 : [bams_cond1]).collect { it.toString() }.join(',')
    def b2_list = (bams_cond2 instanceof List ? bams_cond2 : [bams_cond2]).collect { it.toString() }.join(',')
    """
    printf '%s\\n' "${b1_list}" > ${prefix}.b1.txt
    printf '%s\\n' "${b2_list}" > ${prefix}.b2.txt

    rmats.py \\
        --task post \\
        ${args} \\
        --nthread ${task.cpus} \\
        --b1 ${prefix}.b1.txt \\
        --b2 ${prefix}.b2.txt \\
        --gtf ${reference_gtf} \\
        --readLength ${read_length} \\
        --tmp rmats_tmp \\
        --od ${prefix}_rmats_post
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}_rmats_post
    for ev in SE A5SS A3SS MXE RI; do
        printf "ID\\tGeneID\\tgeneSymbol\\tPValue\\tFDR\\tIncLevelDifference\\n" > ${prefix}_rmats_post/\${ev}.MATS.JC.txt
        printf "ID\\tGeneID\\tgeneSymbol\\tPValue\\tFDR\\tIncLevelDifference\\n" > ${prefix}_rmats_post/\${ev}.MATS.JCEC.txt
    done
    printf "EventType\\tTotalEventsJC\\n" > ${prefix}_rmats_post/summary.txt
    """
}
