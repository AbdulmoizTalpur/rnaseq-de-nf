include { VALIDATE_SAMPLESHEET } from '../modules/local/validate_samplesheet'
include { FASTQC               } from '../modules/local/fastqc'
include { FASTP                } from '../modules/local/fastp'
include { SALMON_INDEX         } from '../modules/local/salmon_index'
include { SALMON_QUANT         } from '../modules/local/salmon_quant'
include { MULTIQC              } from '../modules/local/multiqc'
include { DESEQ2_REPORT        } from '../modules/local/deseq2_report'

workflow RNASEQ_DE {

    ch_versions = Channel.empty()

    ch_samplesheet_in  = Channel.fromPath(params.input, checkIfExists: true)
    ch_validate_script = Channel.fromPath("${projectDir}/bin/validate_samplesheet.py", checkIfExists: true)
    ch_tx2gene         = Channel.fromPath(params.tx2gene, checkIfExists: true)
    ch_multiqc_config  = Channel.fromPath(params.multiqc_config, checkIfExists: true)
    ch_deseq2_script   = Channel.fromPath("${projectDir}/bin/run_deseq2.R", checkIfExists: true)
    ch_deseq2_rmd      = Channel.fromPath("${projectDir}/assets/deseq2_report.Rmd", checkIfExists: true)

    // 1. Validate samplesheet schema & experimental design
    VALIDATE_SAMPLESHEET(
        ch_samplesheet_in,
        ch_validate_script
    )
    ch_versions = ch_versions.mix(VALIDATE_SAMPLESHEET.out.versions)

    // 2. Construct read channels and verify FASTQ existence on host
    ch_reads = VALIDATE_SAMPLESHEET.out.samplesheet
        .splitCsv(header: true)
        .map { row ->
            def single_end = !row.fastq_2 || row.fastq_2.trim().isEmpty()
            def meta = [
                id        : row.sample.trim(),
                condition : row.condition.trim(),
                single_end: single_end
            ]
            def reads = single_end
                ? file(row.fastq_1.trim(), checkIfExists: true)
                : [
                    file(row.fastq_1.trim(), checkIfExists: true),
                    file(row.fastq_2.trim(), checkIfExists: true)
                ]
            return tuple(meta, reads)
        }

    // 3. Raw read QC & adapter/quality trimming
    FASTQC(ch_reads)
    ch_versions = ch_versions.mix(FASTQC.out.versions.first())

    FASTP(ch_reads)
    ch_versions = ch_versions.mix(FASTP.out.versions.first())

    // 4. Build or load Salmon transcriptome index
    if (params.salmon_index) {
        ch_salmon_index = Channel.fromPath(params.salmon_index, checkIfExists: true).first()
    } else {
        ch_transcriptome = Channel.fromPath(params.transcriptome_fasta, checkIfExists: true)
        SALMON_INDEX(ch_transcriptome)
        ch_salmon_index = SALMON_INDEX.out.index.first()
        ch_versions = ch_versions.mix(SALMON_INDEX.out.versions)
    }

    // 5. Transcript-level quantification
    SALMON_QUANT(
        FASTP.out.reads,
        ch_salmon_index
    )
    ch_versions = ch_versions.mix(SALMON_QUANT.out.versions.first())

    // 6. Differential expression & interactive R Markdown HTML report
    ch_salmon_dirs = SALMON_QUANT.out.results
        .map { meta, dir -> dir }
        .collect()

    DESEQ2_REPORT(
        VALIDATE_SAMPLESHEET.out.samplesheet,
        ch_salmon_dirs,
        ch_tx2gene,
        ch_deseq2_script,
        ch_deseq2_rmd
    )
    ch_versions = ch_versions.mix(DESEQ2_REPORT.out.versions)

    // 7. Collect software versions YAML and MultiQC custom-content table
    ch_versions
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'software_versions.yml',
            sort: true,
            newLine: true
        )

    ch_versions_mqc = ch_versions
        .collect()
        .map { files ->
            def rows = []
            files.sort { it.text }.each { f ->
                def proc = ''
                f.readLines().each { line ->
                    def trimmed = line.trim()
                    if (trimmed.endsWith(':') && !line.startsWith(' ')) {
                        proc = trimmed.replaceAll('[:"]', '')
                    } else if (trimmed.contains(':') && proc) {
                        def parts = trimmed.split(':', 2)
                        def tool = parts[0].trim()
                        def ver  = parts[1].trim().replaceAll('"', '')
                        rows << "      <tr><td><code>${proc}</code></td><td>${tool}</td><td>${ver}</td></tr>"
                    }
                }
            }
            def mqcLines = [
                "id: 'software_versions'",
                "section_name: 'Software Versions'",
                "plot_type: 'html'",
                "description: 'Software versions collected from containerized pipeline processes.'",
                "data: |",
                "  <table class=\"table table-striped table-condensed\">",
                "    <thead><tr><th>Process</th><th>Tool</th><th>Version</th></tr></thead>",
                "    <tbody>"
            ] + rows + [
                "    </tbody>",
                "  </table>"
            ]
            return mqcLines.join('\n') + '\n'
        }
        .collectFile(name: 'software_versions_mqc.yaml')

    // 8. Aggregate QC metrics into MultiQC report
    ch_multiqc_files = Channel.empty()
        .mix(FASTQC.out.zip.map { meta, zip -> zip }.flatten())
        .mix(FASTP.out.json.map { meta, json -> json })
        .mix(SALMON_QUANT.out.results.map { meta, dir -> dir })
        .collect()

    MULTIQC(
        ch_multiqc_files,
        ch_multiqc_config,
        ch_versions_mqc
    )
}
