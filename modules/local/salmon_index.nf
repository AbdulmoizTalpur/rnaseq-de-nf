process SALMON_INDEX {
    tag "${transcriptome_fasta.name}"
    label 'process_medium'
    container 'quay.io/biocontainers/salmon:1.10.3--h6dccd9a_2'

    input:
    path transcriptome_fasta

    output:
    path "salmon_index", emit: index
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    salmon index \\
        -t "${transcriptome_fasta}" \\
        -i salmon_index \\
        -k ${params.salmon_kmer} \\
        -p $task.cpus \\
        ${args}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$(salmon --version | sed 's/salmon //')
    END_VERSIONS
    """
}
