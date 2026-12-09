/*
========================================================================================
    IMPORT LOCAL MODULES/SUBWORKFLOWS
========================================================================================
*/

/*
 * MODULES
 */
include { AWK as AWK_EXTRACT_SUMMITS                                   } from "../modules/local/linux/awk"
include { AWK as AWK_NAME_PEAK_BED                                     } from "../modules/local/linux/awk"
include { CUT as PEAK_TO_BED                                           } from '../modules/local/linux/cut'
include { FRAG_LEN_HIST                                                } from "../modules/local/python/frag_len_hist"
include { IGV_SESSION                                                  } from "../modules/local/python/igv_session"
include { SAMTOOLS_CUSTOMVIEW                                          } from "../modules/local/samtools_custom_view"

/*
 * SUBWORKFLOWS
 */
include { ALIGN_BOWTIE2                                                } from "../subworkflows/local/align_bowtie2"
include { CONSENSUS_PEAKS                                              } from "../subworkflows/local/consensus_peaks"
include { CONSENSUS_PEAKS as CONSENSUS_PEAKS_ALL                       } from "../subworkflows/local/consensus_peaks"
include { DEDUPLICATE_LINEAR                                           } from "../subworkflows/local/deduplicate_linear"
include { DEEPTOOLS_QC                                                 } from "../subworkflows/local/deeptools_qc"
include { EXTRACT_FRAGMENTS                                            } from "../subworkflows/local/extract_fragments"
include { EXTRACT_METADATA_AWK as EXTRACT_BT2_SPIKEIN_META             } from "../subworkflows/local/extract_metadata_awk"
include { EXTRACT_METADATA_AWK as EXTRACT_BT2_TARGET_META              } from "../subworkflows/local/extract_metadata_awk"
include { EXTRACT_METADATA_AWK as EXTRACT_PICARD_DUP_META              } from "../subworkflows/local/extract_metadata_awk"
include { FASTQC_TRIMGALORE                                            } from "../subworkflows/local/fastqc_trimgalore"
include { MARK_DUPLICATES_PICARD                                       } from "../subworkflows/local/mark_duplicates_picard"
include { MARK_DUPLICATES_PICARD as DEDUPLICATE_PICARD                 } from "../subworkflows/local/mark_duplicates_picard"
include { PEAK_QC                                                      } from "../subworkflows/local/peak_qc"
include { PREPARE_GENOME                                               } from "../subworkflows/local/prepare_genome"
include { PREPARE_PEAKCALLING                                          } from "../subworkflows/local/prepare_peakcalling"
include { SAMTOOLS_VIEW_SORT_STATS as FILTER_READS                     } from "../subworkflows/local/samtools_view_sort_stats"

/*
========================================================================================
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
========================================================================================
*/

/*
 * MODULES
 */
include { CAT_FASTQ                                                    } from "../modules/nf-core/cat/fastq"
include { DEEPTOOLS_COMPUTEMATRIX as DEEPTOOLS_COMPUTEMATRIX_GENE      } from "../modules/nf-core/deeptools/computematrix"
include { DEEPTOOLS_COMPUTEMATRIX as DEEPTOOLS_COMPUTEMATRIX_GENE_ALL  } from "../modules/nf-core/deeptools/computematrix"
include { DEEPTOOLS_COMPUTEMATRIX as DEEPTOOLS_COMPUTEMATRIX_PEAKS     } from "../modules/nf-core/deeptools/computematrix"
include { DEEPTOOLS_COMPUTEMATRIX as DEEPTOOLS_COMPUTEMATRIX_PEAKS_ALL } from "../modules/nf-core/deeptools/computematrix"
include { DEEPTOOLS_PLOTHEATMAP as DEEPTOOLS_PLOTHEATMAP_GENE          } from "../modules/nf-core/deeptools/plotheatmap"
include { DEEPTOOLS_PLOTHEATMAP as DEEPTOOLS_PLOTHEATMAP_GENE_ALL      } from "../modules/nf-core/deeptools/plotheatmap"
include { DEEPTOOLS_PLOTHEATMAP as DEEPTOOLS_PLOTHEATMAP_PEAKS         } from "../modules/nf-core/deeptools/plotheatmap"
include { DEEPTOOLS_PLOTHEATMAP as DEEPTOOLS_PLOTHEATMAP_PEAKS_ALL     } from "../modules/nf-core/deeptools/plotheatmap"
include { MACS2_CALLPEAK as MACS2_CALLPEAK_IGG                         } from "../modules/nf-core/macs2/callpeak"
include { MACS2_CALLPEAK as MACS2_CALLPEAK_NOIGG                       } from "../modules/nf-core/macs2/callpeak"
include { MULTIQC                                                      } from '../modules/nf-core/multiqc'
include { PRESEQ_LCEXTRAP                                              } from "../modules/nf-core/preseq/lcextrap"
include { SEACR_CALLPEAK as SEACR_CALLPEAK_IGG                         } from "../modules/nf-core/seacr/callpeak"
include { SEACR_CALLPEAK as SEACR_CALLPEAK_NOIGG                       } from "../modules/nf-core/seacr/callpeak"

/*
 * FUNCTIONS
 */

include { methodsDescriptionText                                       } from '../subworkflows/local/utils_nfcore_cutandrun_pipeline'
include { paramsSummaryMap                                             } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                                         } from '../subworkflows/nf-core/utils_nfcore_pipeline'

/*
========================================================================================
    RUN MAIN WORKFLOW
========================================================================================
*/

workflow CUTANDRUN {
    take:
    ch_input             // channel: samplesheet read in from --input
    ch_blacklist
    ch_bt2_to_csv_awk
    ch_dummy_file
    prepare_tool_indices
    callers
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def frag_len_header_mqc = file("${projectDir}/assets/multiqc/frag_len_header.txt", checkIfExists: true)
    def frip_score_header_mqc = file("${projectDir}/assets/multiqc/frip_score_header.txt", checkIfExists: true)
    def linear_duplication_header_mqc = file("${projectDir}/assets/multiqc/linear_duplication_header.txt", checkIfExists: true)
    def peak_counts_consensus_header_mqc = file("${projectDir}/assets/multiqc/peak_counts_consensus_header.txt", checkIfExists: true)
    def peak_counts_header_mqc = file("${projectDir}/assets/multiqc/peak_counts_header.txt", checkIfExists: true)
    def peak_reprod_header_mqc = file("${projectDir}/assets/multiqc/peak_reprod_header.txt", checkIfExists: true)

    def ch_versions = Channel.empty()
    def ch_multiqc_files = Channel.empty()

    ch_input
        .map { meta, fastq ->
            // MultiQC's table_sample_merge needs ids that never end in _1 or _2
            meta.id = meta.id.split("_")[0..-2].join("_")
            [meta, fastq]
        }
        .groupTuple(by: [0])
        .branch { meta, fastq ->
            single: fastq.size() == 1
            return [meta, fastq.flatten()]
            multiple: fastq.size() > 1
            return [meta, fastq.flatten()]
        }
        .set { ch_fastq }

    /*
     * SUBWORKFLOW: Uncompress and prepare reference genome files
     */
    if (params.run_genome_prep) {
        PREPARE_GENOME(
            prepare_tool_indices,
            ch_blacklist,
        )
        ch_versions = ch_versions.mix(PREPARE_GENOME.out.versions)
    }

    /*
     * MODULE: Concatenate FastQ files from same sample if required
     */
    if (params.run_cat_fastq) {
        CAT_FASTQ(
            ch_fastq.multiple
        )
        ch_versions = ch_versions.mix(CAT_FASTQ.out.versions)

        CAT_FASTQ.out.reads
            .mix(ch_fastq.single)
            .set { ch_cat_fastq }
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [READS]]
    //ch_cat_fastq | view

    /*
     * SUBWORKFLOW: Read QC, trim adapters and perform post-trim read QC
     */
    if (params.run_trim_galore_fastqc) {
        FASTQC_TRIMGALORE(
            ch_cat_fastq,
            params.skip_fastqc,
            params.skip_trimming,
        )
        ch_trimmed_reads = FASTQC_TRIMGALORE.out.reads
        ch_versions = ch_versions.mix(FASTQC_TRIMGALORE.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.fastqc_zip.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.trim_zip.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.trim_json.collect { it[1] }.ifEmpty([]))
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [READS]]
    //FASTQC_TRIMGALORE.out.reads | view

    /*
    * SUBWORKFLOW: Alignment to target and spikein genome using botwtie2
    */
    ch_orig_bam = Channel.empty()
    ch_orig_spikein_bam = Channel.empty()
    ch_bowtie2_log = Channel.empty()
    ch_bowtie2_spikein_log = Channel.empty()
    ch_samtools_bam = Channel.empty()
    ch_samtools_bai = Channel.empty()
    ch_samtools_flagstat = Channel.empty()
    ch_samtools_spikein_bam = Channel.empty()
    ch_samtools_spikein_bai = Channel.empty()
    ch_samtools_spikein_stats = Channel.empty()
    ch_samtools_spikein_flagstat = Channel.empty()
    ch_samtools_spikein_idxstats = Channel.empty()
    if (params.run_alignment) {
        if (params.aligner == "bowtie2") {
            ALIGN_BOWTIE2(
                ch_trimmed_reads,
                PREPARE_GENOME.out.bowtie2_index,
                PREPARE_GENOME.out.bowtie2_spikein_index,
                PREPARE_GENOME.out.fasta,
                PREPARE_GENOME.out.spikein_fasta,
            )
            ch_versions = ch_versions.mix(ALIGN_BOWTIE2.out.versions)
            ch_orig_bam = ALIGN_BOWTIE2.out.orig_bam
            ch_orig_spikein_bam = ALIGN_BOWTIE2.out.orig_spikein_bam
            ch_bowtie2_log = ALIGN_BOWTIE2.out.bowtie2_log
            ch_bowtie2_spikein_log = ALIGN_BOWTIE2.out.bowtie2_spikein_log

            ch_samtools_bam = ALIGN_BOWTIE2.out.bam
            ch_samtools_bai = ALIGN_BOWTIE2.out.bai
            ch_samtools_flagstat = ALIGN_BOWTIE2.out.flagstat

            ch_samtools_spikein_bam = ALIGN_BOWTIE2.out.spikein_bam
            ch_samtools_spikein_bai = ALIGN_BOWTIE2.out.spikein_bai
            ch_samtools_spikein_stats = ALIGN_BOWTIE2.out.spikein_stats
            ch_samtools_spikein_flagstat = ALIGN_BOWTIE2.out.spikein_flagstat
            ch_samtools_spikein_idxstats = ALIGN_BOWTIE2.out.spikein_idxstats
            ch_multiqc_files = ch_multiqc_files.mix(ALIGN_BOWTIE2.out.stats.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(ALIGN_BOWTIE2.out.idxstats.collect { it[1] }.ifEmpty([]))
        }
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [BAM]]
    //ch_samtools_bam | view

    /*
     * SUBWORKFLOW: extract aligner metadata
     */
    ch_metadata_bt2_target = Channel.empty()
    ch_metadata_bt2_spikein = Channel.empty()
    if (params.aligner == "bowtie2" && params.run_alignment) {
        EXTRACT_BT2_TARGET_META(
            ch_bowtie2_log,
            ch_bt2_to_csv_awk,
            true,
        )
        ch_metadata_bt2_target = EXTRACT_BT2_TARGET_META.out.metadata
        ch_versions = ch_versions.mix(EXTRACT_BT2_TARGET_META.out.versions)

        EXTRACT_BT2_SPIKEIN_META(
            ch_bowtie2_spikein_log,
            ch_bt2_to_csv_awk,
            true,
        )
        ch_metadata_bt2_spikein = EXTRACT_BT2_SPIKEIN_META.out.metadata
    }
    //ch_metadata_bt2_target | view
    //ch_metadata_bt2_spikein | view

    /*
     *  SUBWORKFLOW: Filter reads based some standard measures
     *  - Unmapped reads 0x004
     *  - Mate unmapped 0x0008
     *  - Multi-mapped reads
     *  - Filter out reads aligned to blacklist regions
     *  - Filter out reads below a threshold q score
     *  - Filter out mitochondrial reads (if required)
     */
    if (params.run_read_filter) {
        FILTER_READS(
            ch_samtools_bam,
            PREPARE_GENOME.out.allowed_regions.collect { it[1] }.ifEmpty([]),
            PREPARE_GENOME.out.fasta,
        )
        ch_samtools_bam = FILTER_READS.out.bam
        ch_samtools_bai = FILTER_READS.out.bai
        ch_samtools_flagstat = FILTER_READS.out.flagstat

        ch_versions = ch_versions.mix(FILTER_READS.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(FILTER_READS.out.stats.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(FILTER_READS.out.idxstats.collect { it[1] }.ifEmpty([]))
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [BAM]]
    //ch_samtools_bam | view

    /*
     * MODULE: Run preseq on BAM files before de-duplication
    */
    if (params.run_preseq) {
        PRESEQ_LCEXTRAP(
            ch_samtools_bam
        )
        ch_versions = ch_versions.mix(PRESEQ_LCEXTRAP.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(PRESEQ_LCEXTRAP.out.lc_extrap.collect { it[1] }.ifEmpty([]))
    }

    /*
     * SUBWORKFLOW: Mark duplicates on all samples
     */
    ch_markduplicates_metrics = Channel.empty()
    if (params.run_mark_dups) {
        MARK_DUPLICATES_PICARD(
            ch_samtools_bam,
            ch_samtools_bai,
            true,
            PREPARE_GENOME.out.fasta.collect(),
            PREPARE_GENOME.out.fasta_index.collect(),
        )
        ch_samtools_bam = MARK_DUPLICATES_PICARD.out.bam
        ch_samtools_bai = MARK_DUPLICATES_PICARD.out.bai
        ch_samtools_flagstat = MARK_DUPLICATES_PICARD.out.flagstat
        ch_markduplicates_metrics = MARK_DUPLICATES_PICARD.out.metrics

        ch_versions = ch_versions.mix(MARK_DUPLICATES_PICARD.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(MARK_DUPLICATES_PICARD.out.stats.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(MARK_DUPLICATES_PICARD.out.idxstats.collect { it[1] }.ifEmpty([]))
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [BAM]]
    //ch_samtools_bam | view

    /*
     * SUBWORKFLOW: Remove duplicates - default is on IgG controls only
     */
    if (params.run_remove_dups) {
        DEDUPLICATE_PICARD(
            ch_samtools_bam,
            ch_samtools_bai,
            params.dedup_target_reads,
            PREPARE_GENOME.out.fasta.collect(),
            PREPARE_GENOME.out.fasta_index.collect(),
        )
        ch_samtools_bam = DEDUPLICATE_PICARD.out.bam
        ch_samtools_bai = DEDUPLICATE_PICARD.out.bai
        ch_samtools_flagstat = DEDUPLICATE_PICARD.out.flagstat

        ch_versions = ch_versions.mix(DEDUPLICATE_PICARD.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(DEDUPLICATE_PICARD.out.stats.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(DEDUPLICATE_PICARD.out.idxstats.collect { it[1] }.ifEmpty([]))
    }
    //EXAMPLE CHANNEL STRUCT: [[id:h3k27me3_R1, group:h3k27me3, replicate:1, single_end:false, is_control:false], [BAM]]
    //ch_samtools_bai | view

    /*
    * SUBWORKFLOW: extract duplication stats from picard report
    */
    ch_metadata_picard_duplicates = Channel.empty()
    if (params.run_mark_dups) {
        EXTRACT_PICARD_DUP_META(
            ch_markduplicates_metrics,
            ch_dummy_file.collect(),
            false,
        )
        ch_metadata_picard_duplicates = EXTRACT_PICARD_DUP_META.out.metadata
        ch_versions = ch_versions.mix(EXTRACT_PICARD_DUP_META.out.versions)
    }
    //ch_metadata_picard_duplicates | view


    /*
     * SUBWORKFLOW: Remove linear amplification duplicates - default is false
     */
    ch_linear_metrics = Channel.empty()
    if (params.run_remove_linear_dups) {
        DEDUPLICATE_LINEAR(
            ch_samtools_bam,
            ch_samtools_bai,
            PREPARE_GENOME.out.fasta.collect(),
            params.dedup_target_reads,
            linear_duplication_header_mqc,
        )
        ch_samtools_bam = DEDUPLICATE_LINEAR.out.bam
        ch_samtools_bai = DEDUPLICATE_LINEAR.out.bai
        ch_samtools_flagstat = DEDUPLICATE_LINEAR.out.flagstat
        ch_linear_metrics = DEDUPLICATE_LINEAR.out.metrics
        ch_versions = ch_versions.mix(DEDUPLICATE_LINEAR.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(DEDUPLICATE_LINEAR.out.stats.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(DEDUPLICATE_LINEAR.out.idxstats.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(DEDUPLICATE_LINEAR.out.linear_metrics_mqc.collect { it[1] }.ifEmpty([]))
    }

    ch_bedgraph = Channel.empty()
    ch_bigwig = Channel.empty()
    ch_seacr_peaks = Channel.empty()
    ch_macs2_peaks = Channel.empty()
    ch_peaks_primary = Channel.empty()
    ch_peaks_secondary = Channel.empty()
    ch_peaks_summits = Channel.empty()
    ch_consensus_peaks = Channel.empty()
    ch_consensus_peaks_unfilt = Channel.empty()
    if (params.run_peak_calling) {
        /*
        * SUBWORKFLOW: Convert BAM files to bedgraph/bigwig and apply configured normalisation strategy
        */
        PREPARE_PEAKCALLING(
            ch_samtools_bam,
            ch_samtools_bai,
            PREPARE_GENOME.out.chrom_sizes.collect(),
            ch_dummy_file,
            params.normalisation_mode,
            ch_metadata_bt2_spikein,
        )
        ch_bedgraph = PREPARE_PEAKCALLING.out.bedgraph
        ch_bigwig = PREPARE_PEAKCALLING.out.bigwig
        ch_versions = ch_versions.mix(PREPARE_PEAKCALLING.out.versions)

        /*
         * CHANNEL: Separate bedgraphs into target/control
         */
        ch_bedgraph
            .filter { it -> it[0].is_control == false }
            .set { ch_bedgraph_target }
        ch_bedgraph
            .filter { it -> it[0].is_control == true }
            .set { ch_bedgraph_control }
        //ch_bedgraph_target | view
        //ch_bedgraph_control | view

        /*
        * CHANNEL: Separate bams into target/control
        */
        ch_samtools_bam
            .filter { it -> it[0].is_control == false }
            .set { ch_bam_target }
        ch_samtools_bam
            .filter { it -> it[0].is_control == true }
            .set { ch_bam_control }
        //ch_bam_target | view
        //ch_bam_control | view

        if (params.use_control) {
            /*
            * MODULE: Call peaks using SEACR with IgG control
            */
            if ('seacr' in callers) {
                /*
                * CHANNEL: Create target/control pairings
                */
                ch_bedgraph_control
                    .map { row -> [row[0].control_group + "_" + row[0].replicate, row] }
                    .cross(ch_bedgraph_target.map { row -> [row[0].control_group, row] })
                    .map { row ->
                        [row[1][1][0], row[1][1][1], row[0][1][1]]
                    }
                    .set { ch_bedgraph_paired }
                // EXAMPLE CHANNEL STRUCT: [[META], TARGET_BEDGRAPH, CONTROL_BEDGRAPH]

                SEACR_CALLPEAK_IGG(
                    ch_bedgraph_paired,
                    params.seacr_peak_threshold,
                )
                ch_seacr_peaks = SEACR_CALLPEAK_IGG.out.bed
                ch_versions = ch_versions.mix(SEACR_CALLPEAK_IGG.out.versions)
            }

            if ('macs2' in callers) {
                /*
                * CHANNEL: Create target/control pairings
                */
                ch_bam_control
                    .map { row -> [row[0].control_group + "_" + row[0].replicate, row] }
                    .cross(ch_bam_target.map { row -> [row[0].control_group, row] })
                    .map { row ->
                        [row[1][1][0], row[1][1][1], row[0][1][1]]
                    }
                    .set { ch_bam_paired }
                // EXAMPLE CHANNEL STRUCT: [[META], TARGET_BAM, CONTROL_BAM]
                //ch_bam_paired | view

                MACS2_CALLPEAK_IGG(
                    ch_bam_paired,
                    params.macs_gsize,
                )
                ch_macs2_peaks = MACS2_CALLPEAK_IGG.out.peak
                ch_peaks_summits = MACS2_CALLPEAK_IGG.out.bed
                ch_versions = ch_versions.mix(MACS2_CALLPEAK_IGG.out.versions)
            }
        }
        else {
            /*
            * MODULE: Call peaks without IgG Control
            */
            if ('seacr' in callers) {
                /*
                * CHANNEL: Add fake control channel
                */
                ch_bedgraph_target
                    .map { row -> [row[0], row[1], []] }
                    .set { ch_bedgraph_target_fctrl }
                // EXAMPLE CHANNEL STRUCT: [[META], BED, FAKE_CTRL]
                // ch_bedgraph_target_fctrl | view

                SEACR_CALLPEAK_NOIGG(
                    ch_bedgraph_target_fctrl,
                    params.seacr_peak_threshold,
                )
                ch_seacr_peaks = SEACR_CALLPEAK_NOIGG.out.bed
                ch_versions = ch_versions.mix(SEACR_CALLPEAK_NOIGG.out.versions)
            }

            if ('macs2' in callers) {
                /*
                * CHANNEL: Add fake control channel
                */
                ch_bam_target
                    .map { row -> [row[0], row[1], []] }
                    .set { ch_samtools_bam_target_fctrl }
                // EXAMPLE CHANNEL STRUCT: [[META], BAM, FAKE_CTRL]
                //ch_samtools_bam_target_fctrl | view

                MACS2_CALLPEAK_NOIGG(
                    ch_samtools_bam_target_fctrl,
                    params.macs_gsize,
                )
                ch_macs2_peaks = MACS2_CALLPEAK_NOIGG.out.peak
                ch_peaks_summits = MACS2_CALLPEAK_NOIGG.out.bed
                ch_versions = ch_versions.mix(MACS2_CALLPEAK_NOIGG.out.versions)
            }
        }

        if ("macs2" in callers) {
            /*
            * MODULE: Convert narrow or broad peak to bed
            */
            PEAK_TO_BED(ch_macs2_peaks)
            ch_macs2_peaks = PEAK_TO_BED.out.file
            ch_versions = ch_versions.mix(PEAK_TO_BED.out.versions)
        }

        // Identify the primary peak data stream for downstream analysis
        if ('seacr' in callers) {
            ch_peaks_primary = ch_seacr_peaks
            ch_peaks_secondary = ch_macs2_peaks
        }
        if ('macs2' in callers) {
            ch_peaks_primary = ch_macs2_peaks
            ch_peaks_secondary = ch_seacr_peaks
        }

        if ('seacr' in callers) {
            /*
            * MODULE: Extract summits from seacr peak beds
            */
            AWK_EXTRACT_SUMMITS(
                ch_peaks_primary
            )
            ch_peaks_summits = AWK_EXTRACT_SUMMITS.out.file
            ch_versions = ch_versions.mix(AWK_EXTRACT_SUMMITS.out.versions)
        }

        /*
        * MODULE: Add sample identifier column to peak beds
        */
        AWK_NAME_PEAK_BED(
            ch_peaks_primary
        )
        ch_versions = ch_versions.mix(AWK_NAME_PEAK_BED.out.versions)
        // EXAMPLE CHANNEL STRUCT: [[META], BED]
        //AWK_NAME_PEAK_BED.out.file | view

        if (params.run_consensus_all) {
            /*
            * CHANNEL: Group all samples, filter where the number in the group is > 1
            */
            AWK_NAME_PEAK_BED.out.file
                .map { row -> [1, row[1]] }
                .groupTuple(by: [0])
                .map { row ->
                    def new_meta = [:]
                    new_meta.put("id", "all_samples")
                    [new_meta, row[1].flatten()]
                }
                .map { row ->
                    [row[0], row[1], row[1].size()]
                }
                .filter { row -> row[2] > 1 }
                .map { row ->
                    [row[0], row[1]]
                }
                .set { ch_peaks_bed_all }
            // EXAMPLE CHANNEL STRUCT: [[id: all_samples], [BED1, BED2, BEDn...], count]
            //ch_peaks_bed_all | view

            /*
            * SUBWORKFLOW: Construct group consensus peaks
            */
            CONSENSUS_PEAKS_ALL(
                ch_peaks_bed_all
            )
            ch_consensus_peaks = CONSENSUS_PEAKS_ALL.out.filtered_bed
            ch_consensus_peaks_unfilt = CONSENSUS_PEAKS_ALL.out.merged_bed
            ch_versions = ch_versions.mix(CONSENSUS_PEAKS_ALL.out.versions)
        }
        else {
            /*
            * CHANNEL: Group samples based on group name
            */
            AWK_NAME_PEAK_BED.out.file
                .map { row -> [row[0].group, row[1]] }
                .groupTuple(by: [0])
                .map { row -> [[id: row[0]], row[1].flatten()] }
                .set { ch_peaks_bed_group }
            // EXAMPLE CHANNEL STRUCT: [[id: <GROUP>], [BED1, BED2, BEDn...], count]
            //ch_peaks_bed_group | view

            /*
            * SUBWORKFLOW: Construct group consensus peaks
            * where there is more than 1 replicate in a group
            */
            CONSENSUS_PEAKS(
                ch_peaks_bed_group
            )
            ch_consensus_peaks = CONSENSUS_PEAKS.out.filtered_bed
            ch_consensus_peaks_unfilt = CONSENSUS_PEAKS.out.merged_bed
            ch_versions = ch_versions.mix(CONSENSUS_PEAKS.out.versions)
        }
    }

    if (params.run_reporting) {
        if (params.run_igv) {
            /*
            * MODULE: Create igv session
            */
            IGV_SESSION(
                PREPARE_GENOME.out.fasta.map { it[1] },
                PREPARE_GENOME.out.fasta_index.map { it[1] },
                PREPARE_GENOME.out.bed_index,
                ch_peaks_primary.collect { it[1] }.filter { it -> it.size() > 1 }.ifEmpty([]),
                ch_peaks_secondary.collect { it[1] }.filter { it -> it.size() > 1 }.ifEmpty([]),
                ch_bigwig.collect { it[1] }.ifEmpty([]),
                params.igv_sort_by_groups,
            )
            ch_versions = ch_versions.mix(IGV_SESSION.out.versions)
        }

        if (params.run_deeptools_heatmaps && params.run_peak_calling) {
            /*
            * CHANNEL: Remove IgG from bigwig channel
            */
            ch_bigwig
                .filter { it[0].is_control == false }
                .set { ch_bigwig_no_igg }
            // ch_bigwig_no_igg | view

            /*
            * MODULE: Compute DeepTools matrix used in heatmap plotting for Genes
            */
            DEEPTOOLS_COMPUTEMATRIX_GENE(
                ch_bigwig_no_igg,
                PREPARE_GENOME.out.bed.collect(),
            )
            ch_versions = ch_versions.mix(DEEPTOOLS_COMPUTEMATRIX_GENE.out.versions)

            /*
            * MODULE: Calculate DeepTools heatmap
            */
            DEEPTOOLS_PLOTHEATMAP_GENE(
                DEEPTOOLS_COMPUTEMATRIX_GENE.out.matrix
            )
            ch_versions = ch_versions.mix(DEEPTOOLS_PLOTHEATMAP_GENE.out.versions)

            /*
            * CHANNEL: Structure output for join on id
            */
            ch_peaks_summits
                .map { row -> [row[0].id, row].flatten() }
                .set { ch_peaks_summits_id }
            //ch_peaks_bed_id | view

            /*
            * CHANNEL: Join beds and bigwigs on id
            */
            ch_bigwig_no_igg
                .map { row -> [row[0].id, row].flatten() }
                .join(ch_peaks_summits_id)
                .filter { it -> it[-1].size() > 1 }
                .set { ch_dt_bigwig_summits }
            //ch_dt_peaks | view

            ch_dt_bigwig_summits
                .map { row -> row[[1, 2]] }
                .set { ch_ordered_bigwig }
            //ch_ordered_bigwig | view

            ch_dt_bigwig_summits
                .map { row -> row[-1] }
                .set { ch_ordered_peaks_max }
            //ch_ordered_peaks_max | view

            /*
            * MODULE: Compute DeepTools matrix used in heatmap plotting for Peaks
            */

            DEEPTOOLS_COMPUTEMATRIX_PEAKS(
                ch_ordered_bigwig,
                ch_ordered_peaks_max,
            )

            ch_versions = ch_versions.mix(DEEPTOOLS_COMPUTEMATRIX_PEAKS.out.versions)
            //EXAMPLE CHANNEL STRUCT: [[META], MATRIX]
            //DEEPTOOLS_COMPUTEMATRIX_PEAKS.out.matrix | view

            /*
            * MODULE: Calculate DeepTools heatmap
            */
            DEEPTOOLS_PLOTHEATMAP_PEAKS(
                DEEPTOOLS_COMPUTEMATRIX_PEAKS.out.matrix
            )
            ch_versions = ch_versions.mix(DEEPTOOLS_PLOTHEATMAP_PEAKS.out.versions)

            if (params.dt_calc_all_matrix) {
                /*
                * MODULE: Run calc gene matrix for all samples
                */
                DEEPTOOLS_COMPUTEMATRIX_GENE_ALL(
                    ch_bigwig_no_igg.map { it[1] }.toSortedList().map { [[id: 'all_genes'], it] },
                    PREPARE_GENOME.out.bed.toSortedList(),
                )

                /*
                * MODULE: Calculate DeepTools heatmap for all samples
                */
                DEEPTOOLS_PLOTHEATMAP_GENE_ALL(
                    DEEPTOOLS_COMPUTEMATRIX_GENE_ALL.out.matrix
                )
            }
        }

        if (params.run_deeptools_qc) {
            /*
            * SUBWORKFLOW: Run suite of deeptools QC on bam files
            */
            DEEPTOOLS_QC(
                ch_samtools_bam,
                ch_samtools_bai,
                params.dt_qc_corr_method,
            )
            ch_versions = ch_versions.mix(DEEPTOOLS_QC.out.versions)
            ch_multiqc_files = ch_multiqc_files.mix(DEEPTOOLS_QC.out.correlation_matrix.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(DEEPTOOLS_QC.out.pca_data.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(DEEPTOOLS_QC.out.fingerprint_matrix.collect { it[1] }.ifEmpty([]))
        }

        /*
        * CHANNEL: Filter bais for target only
        */
        ch_samtools_bai
            .filter { it -> it[0].is_control == false }
            .set { ch_bai_target }
        //ch_bai_target | view

        if (params.run_peak_qc && params.run_peak_calling) {
            /*
            * CHANNEL: Filter flagstat for target only
            */
            ch_samtools_flagstat
                .filter { it -> it[0].is_control == false }
                .set { ch_flagstat_target }
            //ch_flagstat_target | view

            /*
            * SUBWORKFLOW: Extract fragments from bam files for fragment-based FRiP score
            */
            EXTRACT_FRAGMENTS(
                ch_bam_target
            )

            /*
            * SUBWORKFLOW: Run suite of peak QC on peaks
            */
            PEAK_QC(
                ch_peaks_primary,
                AWK_NAME_PEAK_BED.out.file,
                ch_consensus_peaks,
                ch_consensus_peaks_unfilt,
                EXTRACT_FRAGMENTS.out.bed,
                ch_flagstat_target,
                params.min_frip_overlap,
                frip_score_header_mqc,
                peak_counts_header_mqc,
                peak_counts_consensus_header_mqc,
                peak_reprod_header_mqc,
            )
            ch_versions = ch_versions.mix(PEAK_QC.out.versions)
            ch_multiqc_files = ch_multiqc_files.mix(PEAK_QC.out.primary_frip_mqc.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(PEAK_QC.out.primary_count_mqc.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(PEAK_QC.out.consensus_count_mqc.collect { it[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(PEAK_QC.out.reprod_perc_mqc.collect { it[1] }.ifEmpty([]))
        }

        /*
        * CHANNEL: Combine bam and bai files on id
        */

        ch_bam_target
            .map { row -> [row[0].id, row].flatten() }
            .join(ch_bai_target.map { row -> [row[0].id, row].flatten() })
            .map { row -> [row[1], row[2], row[4]] }
            .set { ch_bam_bai }
        // EXAMPLE CHANNEL STRUCT: [[META], BAM, BAI]
        //ch_bam_bai | view

        /*
        * MODULE: Calculate fragment lengths
        */
        SAMTOOLS_CUSTOMVIEW(
            ch_bam_bai
        )
        ch_versions = ch_versions.mix(SAMTOOLS_CUSTOMVIEW.out.versions)
        //SAMTOOLS_CUSTOMVIEW.out.tsv | view

        /*
        * CHANNEL: Prepare data for generate reports
        */
        // Make sure files are always in order for resume
        ch_frag_len = SAMTOOLS_CUSTOMVIEW.out.tsv
            .toSortedList { row -> row[0].id }
            .map { list ->
                def output = []
                list.each { v -> output.add(v[1]) }
                [[id: 'fragment_lengths'], output]
            }
        //ch_frag_len | view

        /*
        * MODULE: Calculate fragment length histogram for mqc
        */
        FRAG_LEN_HIST(
            ch_frag_len,
            frag_len_header_mqc,
        )
        ch_versions = ch_versions.mix(FRAG_LEN_HIST.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(FRAG_LEN_HIST.out.frag_len_mqc.collect { it[1] }.ifEmpty([]))
    }


    multiqc_report = Channel.empty()
    if (params.run_multiqc) {
        ch_multiqc_files = ch_multiqc_files.mix(ch_bowtie2_log.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_bowtie2_spikein_log.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_samtools_flagstat.collect { it[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_markduplicates_metrics.collect { it[1] }.ifEmpty([]))

        //
        // Collate and save software versions
        //
        def topic_versions = channel.topic("versions")
            .distinct()
            .branch { entry ->
                versions_file: entry instanceof Path
                versions_tuple: true
            }

        def topic_versions_string = topic_versions.versions_tuple
            .map { process, tool, version ->
                [process[process.lastIndexOf(':') + 1..-1], "  ${tool}: ${version}"]
            }
            .groupTuple(by: 0)
            .map { process, tool_versions ->
                tool_versions.unique().sort()
                "${process}:\n${tool_versions.join('\n')}"
            }

        def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
            .mix(topic_versions_string)
            .collectFile(storeDir: "${outdir}/pipeline_info", name: 'nf_core_cutandrun_software_mqc_versions.yml', sort: true, newLine: true)

        //
        // MODULE: MultiQC
        //
        def summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        def ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
        def ch_multiqc_custom_methods_description = multiqc_methods_description ? file(multiqc_methods_description, checkIfExists: true) : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: false))

        // The pipeline MultiQC config is always used; a user-supplied --multiqc_config is applied on top of it
        def multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)]
        if (multiqc_config) {
            multiqc_configs << file(multiqc_config, checkIfExists: true)
        }
        def multiqc_logo_file = multiqc_logo ? file(multiqc_logo, checkIfExists: true) : []

        MULTIQC(
            ch_multiqc_files.flatten().collect().map { files ->
                [
                    [id: 'cutandrun'],
                    files,
                    multiqc_configs,
                    multiqc_logo_file,
                    [],
                    [],
                ]
            }
        )
        multiqc_report = MULTIQC.out.report.map { _meta, report -> report }.toList()
    }

    emit:
    multiqc_report // channel: /path/to/multiqc_report.html
    versions       = ch_versions // channel: [ path(versions.yml) ]
}

//
// Generate workflow version string
//
def getWorkflowVersion() {
    def version_string = "" as String
    if (workflow.manifest.version) {
        def prefix_v = workflow.manifest.version[0] != 'v' ? 'v' : ''
        version_string += "${prefix_v}${workflow.manifest.version}"
    }

    if (workflow.commitId) {
        def git_shortsha = workflow.commitId.substring(0, 7)
        version_string += "-g${git_shortsha}"
    }

    return version_string
}

//
// Get software versions for pipeline
//
def processVersionsFromYAML(yaml_file) {
    def yaml = new org.yaml.snakeyaml.Yaml()
    def versions = yaml.load(yaml_file).collectEntries { k, v -> [k.tokenize(':')[-1], v] }
    return yaml.dumpAsMap(versions).trim()
}

//
// Get workflow version for pipeline
//
def workflowVersionToYAML() {
    return """
    Workflow:
        ${workflow.manifest.name}: ${getWorkflowVersion()}
        Nextflow: ${workflow.nextflow.version}
    """.stripIndent().trim()
}

//
// Get channel of software versions used in pipeline in YAML format
//
def softwareVersionsToYAML(ch_versions) {
    return ch_versions.unique().map { version -> processVersionsFromYAML(version) }.unique().mix(Channel.of(workflowVersionToYAML()))
}
