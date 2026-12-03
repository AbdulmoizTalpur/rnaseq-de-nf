process FASTQC {
    tag "$meta.id"
    label 'process_low'
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip") , emit: zip
    path "versions.yml"            , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        def ext = reads.name.endsWith('.gz') ? 'fastq.gz' : 'fastq'
        """
        if [ ! -e "${prefix}.${ext}" ]; then
            ln -s "${reads}" "${prefix}.${ext}"
        fi
        fastqc ${args} --threads $task.cpus --dir . "${prefix}.${ext}"

        cat <<END_VERSIONS > versions.yml
        "${task.process}":
            fastqc: \$(fastqc --version | sed 's/FastQC v//')
        END_VERSIONS
        """
    } else {
        def ext = reads[0].name.endsWith('.gz') ? 'fastq.gz' : 'fastq'
        """
        if [ ! -e "${prefix}_1.${ext}" ]; then
            ln -s "${reads[0]}" "${prefix}_1.${ext}"
        fi
        if [ ! -e "${prefix}_2.${ext}" ]; then
            ln -s "${reads[1]}" "${prefix}_2.${ext}"
        fi
        fastqc ${args} --threads $task.cpus --dir . "${prefix}_1.${ext}" "${prefix}_2.${ext}"

        cat <<END_VERSIONS > versions.yml
        "${task.process}":
            fastqc: \$(fastqc --version | sed 's/FastQC v//')
        END_VERSIONS
        """
    }
}
