/*
 * Read QC, read trimming and post trim QC
 */

include { FASTQC     } from '../../modules/nf-core/fastqc'
include { TRIMGALORE } from '../../modules/nf-core/trimgalore'

workflow FASTQC_TRIMGALORE {
    take:
    reads         // channel: [ val(meta), [ reads ] ]
    skip_fastqc   // boolean: true/false
    skip_trimming // boolean: true/false

    main:
    ch_versions = Channel.empty()

    fastqc_html = Channel.empty()
    fastqc_zip = Channel.empty()
    if (!skip_fastqc && skip_trimming) {
        FASTQC(reads).html.set { fastqc_html }
        fastqc_zip = FASTQC.out.zip
    }

    trim_html = Channel.empty()
    trim_zip = Channel.empty()
    trim_log = Channel.empty()
    trim_json = Channel.empty()
    ch_output_reads = reads
    if (!skip_trimming) {
        TRIMGALORE(
            reads
        )
        ch_output_reads = TRIMGALORE.out.reads
        trim_log = TRIMGALORE.out.log
        trim_json = TRIMGALORE.out.json
        fastqc_html = TRIMGALORE.out.raw_html
        fastqc_zip = TRIMGALORE.out.raw_zip
        trim_html = TRIMGALORE.out.html
        trim_zip = TRIMGALORE.out.zip
    }

    emit:
    reads       = ch_output_reads // channel: [ val(meta), [ reads ] ]
    versions    = ch_versions // channel: [ versions.yml ]
    fastqc_html // channel: [ val(meta), [ html ] ]
    fastqc_zip  // channel: [ val(meta), [ zip ] ]
    trim_html   // channel: [ val(meta), [ html ] ]
    trim_zip    // channel: [ val(meta), [ zip ] ]
    trim_log    // channel: [ val(meta), [ txt ] ]
    trim_json   // channel: [ val(meta), [ json ] ]
}
