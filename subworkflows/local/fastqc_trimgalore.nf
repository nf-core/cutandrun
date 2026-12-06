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
        ch_versions = ch_versions.mix(FASTQC.out.versions)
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
        // Trim Galore names its pre-trim reports *_raw_fastqc.*
        def html = TRIMGALORE.out.html.multiMap { meta, files ->
            raw: [meta, [files].flatten().findAll { f -> f.name.endsWith('_raw_fastqc.html') }]
            trimmed: [meta, [files].flatten().findAll { f -> !f.name.endsWith('_raw_fastqc.html') }]
        }
        def zip = TRIMGALORE.out.zip.multiMap { meta, files ->
            raw: [meta, [files].flatten().findAll { f -> f.name.endsWith('_raw_fastqc.zip') }]
            trimmed: [meta, [files].flatten().findAll { f -> !f.name.endsWith('_raw_fastqc.zip') }]
        }
        fastqc_html = html.raw.filter { _meta, files -> !files.isEmpty() }
        fastqc_zip = zip.raw.filter { _meta, files -> !files.isEmpty() }
        trim_html = html.trimmed.filter { _meta, files -> !files.isEmpty() }
        trim_zip = zip.trimmed.filter { _meta, files -> !files.isEmpty() }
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
