// Read QC: adapter + quality trimming and length filtering with fastp.
process FASTP {
    tag "${meta.id}"
    label 'process_low'

    conda 'bioconda::fastp=1.4.0'
    container 'quay.io/biocontainers/fastp:1.4.0--h43da1c4_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*.trim*.fastq.gz'), emit: reads
    tuple val(meta), path('*.fastp.json')    , emit: json
    path '*.fastp.html'                       , emit: html
    path 'versions.yml'                       , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = meta.id
    def io     = meta.single_end
        ? "-i ${reads[0]} -o ${prefix}.trim.fastq.gz"
        : "-i ${reads[0]} -I ${reads[1]} -o ${prefix}.trim_1.fastq.gz -O ${prefix}.trim_2.fastq.gz --detect_adapter_for_pe"
    """
    fastp \\
        ${io} \\
        --thread ${task.cpus} \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html \\
        ${args} \\
        2> ${prefix}.fastp.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed -e 's/fastp //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    def outs = meta.single_end ? "${prefix}.trim.fastq.gz" : "${prefix}.trim_1.fastq.gz ${prefix}.trim_2.fastq.gz"
    """
    for f in ${outs}; do echo "" | gzip > \$f; done
    echo '{"summary":{"before_filtering":{"total_reads":0},"after_filtering":{"total_reads":0}}}' > ${prefix}.fastp.json
    touch ${prefix}.fastp.html
    printf '"%s":\\n    fastp: stub\\n' "${task.process}" > versions.yml
    """
}
