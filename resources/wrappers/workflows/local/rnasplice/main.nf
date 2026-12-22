//
// Alternative Splicing Quantification Workflow (rMATS prep+post + SUPPA2)
//
// Composes vendored nf-core modules:
//   - RMATS_PREP (per-BAM *.rmats prep counts + read outcomes)
//   - RMATS_POST (two-group differential splicing -> *.MATS.JC.txt / *.MATS.JCEC.txt)
//   - SUPPA_GENERATEEVENTS (GTF -> *.ioe events)
//   - SUPPA_MERGE_IOE (merge per-event *.ioe into a single events.ioe file)
//   - SUPPA_PSIPEREVENT (TPM expression + merged .ioe -> condition-prefixed *.psi)
//   - SUPPA_DIFFSPLICE (condition1 vs condition2 -> *.dpsi + *.psivec)
//
// Outputs (*.MATS.JC.txt, *.rmats, *.dpsi) feed directly into bulk-rna-seq's rna_splicing tool.
//

include { RMATS_PREP           } from '../../../modules/nf-core/rmats/prep/main.nf'
include { RMATS_POST           } from '../../../modules/nf-core/rmats/post/main.nf'
include { SUPPA_GENERATEEVENTS } from '../../../modules/nf-core/suppa/generateevents/main.nf'
include { SUPPA_PSIPEREVENT    } from '../../../modules/nf-core/suppa/psiperevent/main.nf'
include { SUPPA_DIFFSPLICE     } from '../../../modules/nf-core/suppa/diffsplice/main.nf'

process SUPPA_MERGE_IOE {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::gawk=5.3.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d8/d887a6a05dec2a1f64fdff0eac40581f9a1ec30301b2c267bde7f564b0f14270/data' :
        'community.wave.seqera.io/library/suppa:2.4--2612fcca3884f6bc' }"

    input:
    tuple val(meta), path(ioe_files)

    output:
    tuple val(meta), path("${prefix}.all_events.ioe"), emit: merged_ioe

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    awk 'FNR==1 && NR!=1 { next } { print }' ${ioe_files} > ${prefix}.all_events.ioe
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf "seqname\\tgene_id\\tevent_id\\talternative_transcripts\\ttotal_transcripts\\n" > ${prefix}.all_events.ioe
    """
}

workflow RNASPLICE {
    take:
    ch_gtf             // channel: [ val(meta), path(gtf) ]
    ch_bams            // channel: [ val(meta), path(bam) ] (optional for rmats; meta.group optional for RMATS_POST)
    ch_tx_cond1        // channel: [ val(meta), path(tpm_cond1) ] (optional for suppa)
    ch_tx_cond2        // channel: [ val(meta), path(tpm_cond2) ] (optional for suppa)
    run_rmats          // val: boolean
    run_suppa          // val: boolean
    read_length        // val: int
    suppa_event_type   // val: string (e.g. 'SE SS MX RI FL')
    suppa_method       // val: string ('empirical' | 'classical')
    condition1_name    // val: string
    condition2_name    // val: string

    main:
    if (condition1_name == condition2_name) {
        error "condition1_name and condition2_name must be distinct (both set to '${condition1_name}')."
    }

    ch_gtf_val   = ch_gtf.first()
    ch_rmats     = channel.empty()
    ch_mats_jc   = channel.empty()
    ch_mats_jcec = channel.empty()
    ch_dpsi      = channel.empty()
    ch_psi       = channel.empty()

    if (run_rmats) {
        ch_bams_split = ch_bams.multiMap { meta, bam ->
            prep_in: tuple(meta, bam)
            post_in: tuple(meta, bam)
        }

        RMATS_PREP(
            ch_bams_split.prep_in,
            ch_gtf_val,
            read_length
        )
        ch_rmats = RMATS_PREP.out.rmats

        // Trigger RMATS_POST automatically when samplesheet defines both condition1_name and condition2_name groups
        ch_post_input = ch_bams_split.post_in
            .join(RMATS_PREP.out.rmats, by: 0)
            .collect(flat: false)
            .filter { entries ->
                def observed_groups = entries.collect { it[0].group }.findAll { it }.toSet()
                if (observed_groups.isEmpty()) {
                    return false
                }
                def g1 = entries.findAll { it[0].group == condition1_name }
                def g2 = entries.findAll { it[0].group == condition2_name }
                if (g1.isEmpty() || g2.isEmpty()) {
                    error "RMATS_POST group mismatch: samplesheet defines groups ${observed_groups}, but requires both condition1_name='${condition1_name}' and condition2_name='${condition2_name}'."
                }
                def bam_names = entries.collect { it[1].name }
                if (bam_names.size() != bam_names.toSet().size()) {
                    error "RMATS_POST requires distinct BAM basenames across samples to prevent staging collisions: ${bam_names}"
                }
                return true
            }
            .map { entries ->
                def g1_bams = entries.findAll { it[0].group == condition1_name }.collect { it[1] }
                def g2_bams = entries.findAll { it[0].group == condition2_name }.collect { it[1] }
                def all_rmats = entries.collect { it[2] }
                tuple([id: "${condition1_name}_vs_${condition2_name}"], g1_bams, g2_bams, all_rmats)
            }

        RMATS_POST(
            ch_post_input,
            ch_gtf_val,
            read_length
        )
        ch_mats_jc   = RMATS_POST.out.mats_jc
        ch_mats_jcec = RMATS_POST.out.mats_jcec
    }

    if (run_suppa) {
        SUPPA_GENERATEEVENTS(
            ch_gtf_val,
            'ioe',
            true,
            suppa_event_type,
            'S',
            10,
            100
        )

        SUPPA_MERGE_IOE(
            SUPPA_GENERATEEVENTS.out.events
        )
        ch_events = SUPPA_MERGE_IOE.out.merged_ioe.first()

        ch_cond1_split = ch_tx_cond1.multiMap { meta, tpm ->
            psi_in:  tuple(meta + [cond: condition1_name], tpm)
            diff_in: tuple(meta, tpm)
        }
        ch_cond2_split = ch_tx_cond2.multiMap { meta, tpm ->
            psi_in:  tuple(meta + [cond: condition2_name], tpm)
            diff_in: tuple(meta, tpm)
        }

        ch_expr_both = ch_cond1_split.psi_in.mix(ch_cond2_split.psi_in)

        SUPPA_PSIPEREVENT(
            ch_expr_both,
            ch_events,
            0
        )
        ch_psi = SUPPA_PSIPEREVENT.out.psi

        ch_psi_branched = ch_psi.branch { meta, psi ->
            cond1: meta.cond == condition1_name
                return tuple([id: meta.id], psi)
            cond2: meta.cond == condition2_name
                return tuple([id: meta.id], psi)
        }

        ch_cond1_pair = ch_cond1_split.diff_in
            .join(ch_psi_branched.cond1, by: 0)
            .map { meta, tpm, psi -> tuple(meta, condition1_name, tpm, psi) }

        ch_cond2_pair = ch_cond2_split.diff_in
            .join(ch_psi_branched.cond2, by: 0)
            .map { meta, tpm, psi -> tuple(meta, condition2_name, tpm, psi) }

        SUPPA_DIFFSPLICE(
            ch_events,
            ch_cond1_pair,
            ch_cond2_pair,
            suppa_method,
            20,
            0.05,
            false,
            true,
            0.05,
            true,
            false,
            false,
            0,
            0
        )
        ch_dpsi = SUPPA_DIFFSPLICE.out.dpsi
    }

    emit:
    rmats     = ch_rmats
    mats_jc   = ch_mats_jc
    mats_jcec = ch_mats_jcec
    psi       = ch_psi
    dpsi      = ch_dpsi
}
