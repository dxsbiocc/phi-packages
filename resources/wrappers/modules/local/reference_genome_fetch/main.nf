process REFERENCE_GENOME_FETCH {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.10.4' :
        'quay.io/biocontainers/python:3.10.4' }"

    input:
    tuple val(meta), path(local_archive)
    val preset
    val ncbi_query
    val chr_style
    val assembly_source
    val primary_only

    output:
    tuple val(meta), path("genome.fa")               , emit: fasta
    tuple val(meta), path("genome.fa.fai")           , emit: fai
    tuple val(meta), path("chrom.sizes")             , emit: chrom_sizes
    tuple val(meta), path("genes.gtf")               , emit: gtf, optional: true
    tuple val(meta), path("genes.gff3")              , emit: gff3, optional: true
    tuple val(meta), path("tx2gene.tsv")             , emit: tx2gene, optional: true
    tuple val(meta), path("chrom_alias.tsv")         , emit: chrom_alias
    tuple val(meta), path("reference_manifest.json") , emit: manifest
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args ?: ''
    def query_opt   = ncbi_query ? "--ncbi_query '${ncbi_query}'" : ''
    def archive_opt = local_archive ? "--local_archive '${local_archive}'" : ''
    def prim_flag   = primary_only ? 'true' : 'false'
    """
    python3 "${moduleDir}/bin/prepare_reference_genome.py" \\
        --outdir . \\
        --preset '${preset}' \\
        ${query_opt} \\
        --chr_style '${chr_style}' \\
        --assembly_source '${assembly_source}' \\
        --primary_only '${prim_flag}' \\
        ${archive_opt} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        reference_genome_fetch: 1.0.0
    END_VERSIONS
    """

    stub:
    """
    printf ">chr1\\nACGTACGTACGT\\n" > genome.fa
    printf "chr1\\t12\\t6\\t12\\t13\\n" > genome.fa.fai
    printf "chr1\\t12\\n" > chrom.sizes
    printf "chr1\\tstub\\texon\\t1\\t12\\t.\\t+\\t.\\tgene_id \\"G1\\"; transcript_id \\"T1\\"; gene_name \\"G1\\";\\n" > genes.gtf
    printf "transcript_id\\tgene_id\\tgene_name\\tgene_biotype\\nT1\\tG1\\tG1\\tprotein_coding\\n" > tx2gene.tsv
    printf "canonical_id\\toriginal_id\\trefseq_accession\\tgenbank_accession\\tensembl_name\\tucsc_name\\trole\\tmolecule_type\\tlength\\nchr1\\tchr1\\t\\t\\t1\\tchr1\\tassembled-molecule\\tChromosome\\t12\\n" > chrom_alias.tsv
    printf '{"schema_version":1,"source":"stub","has_annotation":true,"n_contigs":1}\\n' > reference_manifest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
        reference_genome_fetch: 1.0.0
    END_VERSIONS
    """
}
