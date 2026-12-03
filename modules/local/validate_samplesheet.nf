process VALIDATE_SAMPLESHEET {
    tag "${samplesheet.name}"
    label 'process_single'
    container 'quay.io/biocontainers/multiqc:1.27--pyhdfd78af_0'

    input:
    path samplesheet
    path validate_script

    output:
    path "validated_samplesheet.csv", emit: samplesheet
    path "versions.yml"             , emit: versions

    script:
    """
    python3 ${validate_script} \\
        --input ${samplesheet} \\
        --output validated_samplesheet.csv \\
        --project-dir "${projectDir}" \\
        --skip-file-check

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}
