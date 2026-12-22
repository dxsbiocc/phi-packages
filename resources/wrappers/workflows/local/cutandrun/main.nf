//
// CUT&RUN / CUT&Tag Alignment & Peak Calling Workflow
//
// Composes vendored nf-core modules:
//   - BOWTIE2_ALIGN (paired/single-end FASTQ alignment -> coordinate-sorted BAM)
//   - SAMTOOLS_VIEW (filter unmapped/improperly-paired alignments & index BAM)
//   - BEDTOOLS_GENOMECOV (filtered BAM -> sorted bedGraph for SEACR)
//   - SEACR_CALLPEAK (CUT&RUN/CUT&Tag bedGraph peak calling vs IgG control or top threshold)
//   - MACS3_CALLPEAK (optional MACS3 narrow/broad peak calling from BAM)
//
// Called peaks feed directly into chromatin-profiling (chip_inspect / chip_consensus / chip_super_enhancer).
//

include { BOWTIE2_ALIGN      } from '../../../modules/nf-core/bowtie2/align/main.nf'
include { SAMTOOLS_VIEW      } from '../../../modules/nf-core/samtools/view/main.nf'
include { BEDTOOLS_GENOMECOV } from '../../../modules/nf-core/bedtools/genomecov/main.nf'
include { SEACR_CALLPEAK     } from '../../../modules/nf-core/seacr/callpeak/main.nf'
include { MACS3_CALLPEAK     } from '../../../modules/nf-core/macs3/callpeak/main.nf'

workflow CUTANDRUN {
    take:
    ch_reads         // channel: [ val(meta), path(reads) ] (optional; meta.control optional)
    ch_bowtie2_index // channel: [ val(meta), path(index_dir) ] (optional)
    ch_fasta         // channel: [ val(meta), path(fasta) ] (optional)
    ch_seacr_input   // channel: [ val(meta), path(bedgraph), path(ctrl_bedgraph_or_empty) ]
    ch_macs2_input   // channel: [ val(meta), path(ip_bam), path(ctrl_bam_or_empty) ]
    caller           // val: string ('seacr' | 'macs3' | 'macs2' | 'both')
    seacr_threshold  // val: number (used when ctrl_bedgraph is empty)
    macs2_gsize      // val: string (e.g. 'hs', 'mm', '2.7e9')
    run_align        // val: boolean

    main:
    ch_bam            = channel.empty()
    ch_aligned_macs2  = channel.empty()
    ch_aligned_seacr  = channel.empty()
    ch_seacr_peaks    = channel.empty()
    ch_macs2_peaks    = channel.empty()

    if (run_align) {
        ch_fasta_val = ch_fasta.first()

        BOWTIE2_ALIGN(
            ch_reads,
            ch_bowtie2_index.first(),
            ch_fasta_val,
            false,
            true
        )

        SAMTOOLS_VIEW(
            BOWTIE2_ALIGN.out.bam.map { meta, bam -> tuple(meta, bam, []) },
            ch_fasta_val.map { meta, fasta -> tuple(meta, fasta, []) },
            tuple([id: 'none'], []),
            tuple([id: 'none'], []),
            'bai'
        )
        ch_bam = SAMTOOLS_VIEW.out.bam

        ch_bam_split = ch_bam.multiMap { meta, bam ->
            for_macs2: tuple(meta, bam)
            for_seacr: tuple(meta, bam)
        }

        if (caller in ['macs3', 'macs2', 'both']) {
            // Pair aligned target BAMs with aligned IgG control BAMs when meta.control is set;
            // controls themselves are not called as target peaks.
            ch_aligned_macs2 = ch_bam_split.for_macs2
                .collect(flat: false)
                .flatMap { entries ->
                    def ids = entries.collect { meta, _bam -> meta.id }
                    if (ids.size() != ids.toSet().size()) {
                        error "Duplicate sample IDs detected in CUT&RUN aligned samples: ${ids}"
                    }
                    entries.each { meta, _bam ->
                        if (meta.control && meta.control == meta.id) {
                            error "Sample '${meta.id}' cannot reference itself as its own IgG control."
                        }
                    }
                    def by_id = entries.collectEntries { meta, bam -> [(meta.id): bam] }
                    def ctrl_ids = entries.collect { meta, _bam -> meta.control }.findAll { it }.toSet()
                    entries
                        .findAll { meta, _bam -> !ctrl_ids.contains(meta.id) }
                        .collect { meta, bam ->
                            if (meta.control && !by_id.containsKey(meta.control)) {
                                error "Control sample '${meta.control}' referenced by '${meta.id}' not found among aligned samples."
                            }
                            def ctrl_bam = meta.control ? by_id[meta.control] : []
                            tuple(meta, bam, ctrl_bam)
                        }
                }
        }

        if (caller in ['seacr', 'both']) {
            BEDTOOLS_GENOMECOV(
                ch_bam_split.for_seacr.map { meta, bam -> tuple(meta, bam, 1) },
                [],
                'bedGraph',
                true
            )

            ch_aligned_seacr = BEDTOOLS_GENOMECOV.out.genomecov
                .collect(flat: false)
                .flatMap { entries ->
                    def ids = entries.collect { meta, _bg -> meta.id }
                    if (ids.size() != ids.toSet().size()) {
                        error "Duplicate sample IDs detected in CUT&RUN aligned samples: ${ids}"
                    }
                    entries.each { meta, _bg ->
                        if (meta.control && meta.control == meta.id) {
                            error "Sample '${meta.id}' cannot reference itself as its own IgG control."
                        }
                    }
                    def by_id = entries.collectEntries { meta, bg -> [(meta.id): bg] }
                    def ctrl_ids = entries.collect { meta, _bg -> meta.control }.findAll { it }.toSet()
                    entries
                        .findAll { meta, _bg -> !ctrl_ids.contains(meta.id) }
                        .collect { meta, bg ->
                            if (meta.control && !by_id.containsKey(meta.control)) {
                                error "Control sample '${meta.control}' referenced by '${meta.id}' not found among aligned samples."
                            }
                            def ctrl_bg = meta.control ? by_id[meta.control] : []
                            tuple(meta + [has_ctrl: ctrl_bg != []], bg, ctrl_bg)
                        }
                }
        }
    }

    if (caller in ['seacr', 'both']) {
        ch_all_seacr = ch_seacr_input
            .map { meta, bg, ctrl -> tuple(meta + [has_ctrl: ctrl != []], bg, ctrl) }
            .mix(ch_aligned_seacr)
            .filter { meta, bg, _ctrl ->
                if (!bg || bg.size() == 0) {
                    log.warn "[CUTANDRUN] Skipping SEACR_CALLPEAK for '${meta.id}': target bedGraph is empty (0 bytes)."
                    return false
                }
                return true
            }
            .map { meta, bg, ctrl ->
                if (ctrl && ctrl.size() == 0) {
                    log.warn "[CUTANDRUN] Control bedGraph for '${meta.id}' is empty (0 bytes); falling back to threshold-only SEACR mode."
                    return tuple(meta + [has_ctrl: false], bg, [])
                }
                return tuple(meta, bg, ctrl)
            }

        SEACR_CALLPEAK(
            ch_all_seacr,
            seacr_threshold
        )
        ch_seacr_peaks = SEACR_CALLPEAK.out.bed
    }

    if (caller in ['macs3', 'macs2', 'both']) {
        ch_all_macs2 = ch_macs2_input.mix(ch_aligned_macs2)

        MACS3_CALLPEAK(
            ch_all_macs2,
            macs2_gsize
        )
        ch_macs2_peaks = MACS3_CALLPEAK.out.peak
    }

    emit:
    bam         = ch_bam
    seacr_peaks = ch_seacr_peaks
    macs3_peaks = ch_macs2_peaks
    macs2_peaks = ch_macs2_peaks
}
