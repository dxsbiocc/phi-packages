#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/cutandrun
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/cutandrun
    Website: https://nf-co.re/cutandrun
    Slack  : https://nfcore.slack.com/channels/cutandrun
----------------------------------------------------------------------------------------
*/

include { validateParameters; paramsHelp } from 'plugin/nf-schema'
include { CUTANDRUN                      } from '../workflows/cutandrun'

workflow NFCORE_CUTANDRUN {
    /*
     * WORKFLOW: Run main nf-core/cutandrun analysis pipeline
     */
    CUTANDRUN ()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN ALL WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
 * WORKFLOW: Execute a single named workflow for the pipeline
 * See: https://github.com/nf-core/rnaseq/issues/619
 */
workflow {
    params.fasta     = params.fasta ?: WorkflowMain.getGenomeAttribute(params, 'fasta')
    params.bowtie2   = params.bowtie2 ?: WorkflowMain.getGenomeAttribute(params, 'bowtie2')
    params.gtf       = params.gtf ?: WorkflowMain.getGenomeAttribute(params, 'gtf')
    params.gene_bed  = params.gene_bed ?: WorkflowMain.getGenomeAttribute(params, 'bed12')
    params.blacklist = params.blacklist ?: WorkflowMain.getGenomeAttribute(params, 'blacklist')

    if (params.normalisation_mode == "Spikein") {
        params.spikein_fasta   = params.spikein_fasta ?: WorkflowMain.getGenomeAttributeSpikeIn(params, 'fasta')
        params.spikein_bowtie2 = params.spikein_bowtie2 ?: WorkflowMain.getGenomeAttributeSpikeIn(params, 'bowtie2')
    }

    if (params.help) {
        def logo = NfcoreTemplate.logo(workflow, params.monochrome_logs)
        def citation = '\n' + WorkflowMain.citation(workflow) + '\n'
        def String command = "nextflow run ${workflow.manifest.name} --input samplesheet.csv --genome GRCh37 -profile docker"
        def help_param = (params.help instanceof String && params.help != 'true') ? params.help : ''
        log.info logo + paramsHelp([command: command], help_param) + citation + NfcoreTemplate.dashedLine(params.monochrome_logs)
        System.exit(0)
    }

    if (params.validate_params) {
        validateParameters()
    }

    WorkflowMain.initialise(workflow, params, log, args)

    NFCORE_CUTANDRUN ()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
