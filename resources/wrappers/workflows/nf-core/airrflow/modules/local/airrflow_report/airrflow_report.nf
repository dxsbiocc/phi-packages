process AIRRFLOW_REPORT {
    tag "${meta.id}"
    label 'process_high'
    label 'immcantation_container'

    conda "bioconda::r-enchantr=0.1.3 bioconda::r-dowser=1.2.0"
    container "docker.io/immcantation/airrflow:5.1.0"

    input:
    tuple val(meta), path(tab) // sequence tsv table in AIRR format
    path("Table_sequences.tsv")
    path("Table_sequences_assembled.tsv")
    path(repertoire_report)
    path(css)
    path(logo)

    output:
    tuple val("${task.process}"), val('alakazam'), eval("Rscript -e \"library(alakazam); cat(as.character(packageVersion('alakazam')))\""), emit: versions_alakazam, topic: versions
    tuple val("${task.process}"), val('shazam'), eval("Rscript -e \"library(shazam); cat(as.character(packageVersion('shazam')))\""), emit: versions_shazam, topic: versions
    tuple val("${task.process}"), val('stringr'), eval("Rscript -e \"library(stringr); cat(as.character(packageVersion('stringr')))\""), emit: versions_stringr, topic: versions
    tuple val("${task.process}"), val('dplyr'), eval("Rscript -e \"library(dplyr); cat(as.character(packageVersion('dplyr')))\""), emit: versions_dplyr, topic: versions
    tuple val("${task.process}"), val('knitr'), eval("Rscript -e \"library(knitr); cat(as.character(packageVersion('knitr')))\""), emit: versions_knitr, topic: versions
    tuple val("${task.process}"), val('R'), eval("Rscript -e \"cat(as.character(getRversion()))\""), emit: versions_r, topic: versions
    path("repertoire_comparison"), emit: results_folder
    path("*.html"), emit: report_html

    script:
"""
    execute_report.R --report_file ${repertoire_report}

    """
}
