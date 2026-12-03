process SALMON_QUANT {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/salmon:1.10.3--h6dccd9a_2'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}"), emit: results
    path "versions.yml"                , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = "${meta.id}"
    def gc_flag = params.salmon_gc_bias ? '--gcBias' : ''
    def input_reads = meta.single_end ? "-r \"${reads}\"" : "-1 \"${reads[0]}\" -2 \"${reads[1]}\""
    """
    salmon quant \\
        --index "${index}" \\
        --libType ${params.salmon_lib_type} \\
        ${input_reads} \\
        --validateMappings \\
        ${gc_flag} \\
        --threads $task.cpus \\
        --output "${prefix}" \\
        ${args}

    cat <<END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$(salmon --version | sed 's/salmon //')
    END_VERSIONS
    """
}
