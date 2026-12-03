process DESEQ2_REPORT {
    label 'process_low'
    container "${params.deseq2_container}"

    input:
    path samplesheet
    path salmon_dirs
    path tx2gene
    path run_script
    path rmd_template

    output:
    path "deseq2_report.html"            , emit: report
    path "deseq2_results_all.csv"        , emit: results_all
    path "deseq2_results_significant.csv", emit: results_sig
    path "normalized_counts.csv"         , emit: norm_counts
    path "tpm_counts.csv"                , emit: tpm_counts
    path "deseq2_summary.json"           , emit: summary_json
    path "versions.yml"                  , emit: versions

    script:
    def ref_arg = params.reference_condition ? "--reference \"${params.reference_condition}\"" : ""
    def trt_arg = params.treatment_condition ? "--treatment \"${params.treatment_condition}\"" : ""
    """
    export HOME=\$PWD
    export TMPDIR=\$PWD/tmp
    mkdir -p "\$TMPDIR"

    Rscript "${run_script}" \\
        --samplesheet "${samplesheet}" \\
        --salmon_dir . \\
        --tx2gene "${tx2gene}" \\
        --rmd "${rmd_template}" \\
        ${ref_arg} \\
        ${trt_arg} \\
        --padj ${params.padj_cutoff} \\
        --lfc ${params.lfc_cutoff} \\
        --outdir .
    """
}
