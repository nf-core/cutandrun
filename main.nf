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

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PIPELINE PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Declare every schema param except help here; defaults live in nextflow.config unless set below
params {
    // Input/output options
    input: String?
    outdir: String?
    multiqc_title: String?
    save_reference: Boolean
    save_merged_fastq: Boolean
    save_trimmed: Boolean
    save_spikein_aligned: Boolean
    save_unaligned: Boolean
    save_align_intermed: Boolean
    email: String?
    dump_scale_factors: Boolean
    // Reference data options
    genome: String?
    bowtie2: String? = getGenomeAttribute('bowtie2')
    gtf: String? = getGenomeAttribute('gtf')
    gene_bed: String? = getGenomeAttribute('bed12')
    blacklist: String? = getGenomeAttribute('blacklist')
    spikein_genome: String?
    spikein_bowtie2: String? = getGenomeAttributeSpikeIn('bowtie2')
    spikein_fasta: String? = getGenomeAttributeSpikeIn('fasta')
    fasta: String? = getGenomeAttribute('fasta')
    igenomes_ignore: Boolean
    igenomes_base: String?
    // Flow switching options
    only_input: Boolean
    only_genome: Boolean
    only_preqc: Boolean
    only_alignment: Boolean
    only_filtering: Boolean
    only_peak_calling: Boolean
    run_genome_prep: Boolean
    run_cat_fastq: Boolean
    run_trim_galore_fastqc: Boolean
    run_alignment: Boolean
    run_read_filter: Boolean
    run_preseq: Boolean
    run_mark_dups: Boolean
    run_remove_dups: Boolean
    run_remove_linear_dups: Boolean
    run_peak_calling: Boolean
    run_consensus_all: Boolean
    run_reporting: Boolean
    run_deeptools_heatmaps: Boolean
    run_deeptools_qc: Boolean
    run_peak_qc: Boolean
    run_multiqc: Boolean
    run_igv: Boolean
    skip_fastqc: Boolean
    skip_trimming: Boolean
    skip_removeduplicates: Boolean
    skip_reporting: Boolean
    skip_preseq: Boolean
    skip_igv: Boolean
    skip_dt_qc: Boolean
    skip_heatmaps: Boolean
    skip_peak_qc: Boolean
    skip_multiqc: Boolean
    // Trimming Options
    clip_r1: Integer
    clip_r2: Integer
    three_prime_clip_r1: Integer
    three_prime_clip_r2: Integer
    trim_nextseq: Integer
    // Pipeline Options
    aligner: String?
    normalisation_c: Integer
    minimum_alignment_q_score: Integer
    remove_mitochondrial_reads: Boolean
    mito_name: String?
    dedup_target_reads: Boolean
    remove_linear_duplicates: Boolean
    end_to_end: Boolean
    spikein_no_overlap: Boolean
    normalisation_mode: String?
    normalisation_binsize: Integer
    peakcaller: String?
    use_control: Boolean
    extend_fragments: Boolean
    igg_scale_factor: Float
    seacr_peak_threshold: Float
    seacr_norm: String?
    seacr_stringent: String?
    macs2_qvalue: Float
    macs2_pvalue: Float?
    macs_gsize: Float
    macs2_narrow_peak: Boolean
    macs2_broad_cutoff: Float
    consensus_peak_mode: String?
    replicate_threshold: Float
    igv_show_gene_names: Boolean
    // Reporting Options
    dt_qc_bam_binsize: Integer
    dt_qc_corr_method: String?
    dt_heatmap_gene_beforelen: Integer
    dt_heatmap_gene_bodylen: Integer
    dt_heatmap_gene_afterlen: Integer
    dt_heatmap_peak_beforelen: Integer
    dt_heatmap_peak_afterlen: Integer
    dt_calc_all_matrix: Boolean
    fragment_size: Integer
    min_frip_overlap: Float
    min_peak_overlap: Float
    igv_sort_by_groups: Boolean
    // Institutional config options
    custom_config_version: String?
    custom_config_base: String?
    config_profile_name: String?
    config_profile_description: String?
    config_profile_contact: String?
    config_profile_url: String?
    // Generic options
    version: Boolean
    publish_dir_mode: String?
    email_on_fail: String?
    plaintext_email: Boolean
    max_multiqc_email_size: String?
    monochrome_logs: Boolean
    multiqc_config: String?
    multiqc_logo: String?
    multiqc_methods_description: String?
    validate_params: Boolean
    pipelines_testdata_base_path: String?
    trace_report_suffix: String?
    help_full: Boolean
    show_hidden: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CUTANDRUN               } from './workflows/cutandrun'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_cutandrun_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_cutandrun_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NFCORE_CUTANDRUN {
    take:
    samplesheet // channel: samplesheet read in from --input

    main:

    def caller_list = ['seacr', 'macs2']
    callers = params.peakcaller ? params.peakcaller.split(',').collect { it.trim().toLowerCase() } : ['seacr']
    if ((caller_list + callers).unique().size() != caller_list.size()) {
        error("Invalid variant caller option: ${params.peakcaller}. Valid options: ${caller_list.join(', ')}")
    }

    //
    // WORKFLOW: Run pipeline
    //
    CUTANDRUN(
        samplesheet,
        params.blacklist ? (Channel.from(file(params.blacklist, checkIfExists: true))) : Channel.empty(),
        file("${projectDir}/bin/bt2_report_to_csv.awk", checkIfExists: true),
        file("${projectDir}/assets/dummy_file.txt", checkIfExists: true),
        ["bowtie2"],
        callers,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )

    emit:
    multiqc_report = CUTANDRUN.out.multiqc_report // channel: /path/to/multiqc_report.html
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_CUTANDRUN(
        PIPELINE_INITIALISATION.out.samplesheet
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_CUTANDRUN.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[params.genome].containsKey(attribute)) {
            return params.genomes[params.genome][attribute]
        }
    }
    return null
}

def getGenomeAttributeSpikeIn(attribute) {
    if (params.genomes && params.spikein_genome && params.genomes.containsKey(params.spikein_genome)) {
        if (params.genomes[params.spikein_genome].containsKey(attribute)) {
            return params.genomes[params.spikein_genome][attribute]
        }
    }
    return null
}
