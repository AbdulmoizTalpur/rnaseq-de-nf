#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { RNASEQ_DE } from './workflows/rnaseq_de'

def printHelp() {
    log.info """
    ========================================================================
     rnaseq-de-nf v${workflow.manifest.version} : Bulk RNA-seq Differential Expression
    ========================================================================
    Usage:
      nextflow run main.nf -profile test,docker --outdir results
      nextflow run main.nf -profile docker \\
          --input samplesheet.csv \\
          --transcriptome_fasta transcriptome.fa.gz \\
          --tx2gene tx2gene.tsv \\
          --outdir results

    Required arguments:
      --input                Path to CSV samplesheet (sample,condition,fastq_1,fastq_2)
      --tx2gene              Path to TSV transcript-to-gene mapping (transcript_id,gene_id,gene_symbol)
      --transcriptome_fasta  Path to reference transcriptome FASTA (.fa/.fa.gz)
                             (or supply pre-built index via --salmon_index)

    Optional arguments:
      --salmon_index         Path to pre-built Salmon index directory
      --reference_condition  Reference condition level for DESeq2 contrast
      --treatment_condition  Treatment condition level for DESeq2 contrast
      --padj_cutoff          Adjusted p-value significance cutoff (default: ${params.padj_cutoff})
      --lfc_cutoff           Absolute log2 fold-change cutoff (default: ${params.lfc_cutoff})
      --salmon_kmer          Salmon index k-mer size (default: ${params.salmon_kmer})
      --salmon_lib_type      Salmon library type (default: ${params.salmon_lib_type})
      --salmon_gc_bias       Enable Salmon --gcBias (default: ${params.salmon_gc_bias})
      --outdir               Output directory (default: ${params.outdir})
      --help                 Show this help message
    """.stripIndent()
}

if (params.help) {
    printHelp()
    exit 0
}

// Validate required parameters
if (!params.input) {
    printHelp()
    error "ERROR: --input samplesheet CSV is required."
}
if (!params.tx2gene) {
    printHelp()
    error "ERROR: --tx2gene mapping TSV is required."
}
if (!params.transcriptome_fasta && !params.salmon_index) {
    printHelp()
    error "ERROR: Provide either --transcriptome_fasta or --salmon_index."
}

log.info """
========================================================================
 rnaseq-de-nf v${workflow.manifest.version}
========================================================================
 Input samplesheet   : ${params.input}
 Transcriptome FASTA : ${params.transcriptome_fasta ?: 'N/A (using pre-built index)'}
 Salmon index        : ${params.salmon_index ?: 'Build from transcriptome FASTA'}
 tx2gene mapping     : ${params.tx2gene}
 Contrast            : ${params.treatment_condition ?: 'auto'} vs ${params.reference_condition ?: 'auto'}
 Thresholds          : padj < ${params.padj_cutoff}, |log2FC| >= ${params.lfc_cutoff}
 Output directory    : ${params.outdir}
========================================================================
""".stripIndent()

workflow {
    RNASEQ_DE()
}

workflow.onComplete {
    def status = workflow.success ? 'COMPLETED SUCCESSFULLY' : 'FAILED'
    log.info """
    ========================================================================
     Pipeline ${status} (duration: ${workflow.duration})
    ------------------------------------------------------------------------
     MultiQC Report : ${params.outdir}/multiqc/multiqc_report.html
     DESeq2 Report  : ${params.outdir}/deseq2/deseq2_report.html
     DE Results CSV : ${params.outdir}/deseq2/deseq2_results_all.csv
    ========================================================================
    """.stripIndent()
}
