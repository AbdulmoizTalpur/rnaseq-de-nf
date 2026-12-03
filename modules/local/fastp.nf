process FASTP {
    tag "$meta.id"
    label 'process_low'
    container 'quay.io/biocontainers/fastp:0.24.0--heae3180_1'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.trim.fastq.gz"), emit: reads
    tuple val(meta), path("*.fastp.json")   , emit: json
    tuple val(meta), path("*.fastp.html")   , emit: html
    path "versions.yml"                     , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        fastp \\
            --in1 "${reads}" \\
            --out1 "${prefix}.trim.fastq.gz" \\
            --json "${prefix}.fastp.json" \\
            --html "${prefix}.fastp.html" \\
            --thread $task.cpus \\
            ${args}

        cat <<END_VERSIONS > versions.yml
        "${task.process}":
            fastp: \$(fastp --version 2>&1 | sed 's/fastp //')
        END_VERSIONS
        """
    } else {
        """
        fastp \\
            --in1 "${reads[0]}" \\
            --in2 "${reads[1]}" \\
            --out1 "${prefix}_1.trim.fastq.gz" \\
            --out2 "${prefix}_2.trim.fastq.gz" \\
            --detect_adapter_for_pe \\
            --json "${prefix}.fastp.json" \\
            --html "${prefix}.fastp.html" \\
            --thread $task.cpus \\
            ${args}

        cat <<END_VERSIONS > versions.yml
        "${task.process}":
            fastp: \$(fastp --version 2>&1 | sed 's/fastp //')
        END_VERSIONS
        """
    }
}
