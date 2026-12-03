process MULTIQC {
    label 'process_single'
    container 'quay.io/biocontainers/multiqc:1.27--pyhdfd78af_0'

    input:
    path multiqc_files, stageAs: '?/*'
    path multiqc_config
    path versions_mqc

    output:
    path "multiqc_report.html", emit: report
    path "*_data"             , emit: data
    path "versions.yml"       , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    export HOME=\$PWD
    export MPLCONFIGDIR=\$PWD/.matplotlib
    mkdir -p "\$MPLCONFIGDIR"

    multiqc \\
        --force \\
        --filename multiqc_report.html \\
        --config "${multiqc_config}" \\
        ${args} \\
        .

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/.*version //')
    END_VERSIONS
    """
}
