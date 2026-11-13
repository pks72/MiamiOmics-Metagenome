// Remove host reads: keep only reads (pairs) that do not align (concordantly) to the host index.
process BOWTIE2_HOSTREMOVAL {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::bowtie2=2.5.5'
    container 'quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path('*.host_removed*.fastq.gz'), emit: reads
    tuple val(meta), path('*.bowtie2.log')           , emit: log
    path 'versions.yml'                              , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = meta.id
    def io     = meta.single_end
        ? "-U ${reads[0]} --un-gz ${prefix}.host_removed.fastq.gz"
        : "-1 ${reads[0]} -2 ${reads[1]} --un-conc-gz ${prefix}.host_removed_%.fastq.gz"
    """
    INDEX=\$(find -L ${index} -name '*.rev.1.bt2' -o -name '*.rev.1.bt2l' | head -1 | sed -E 's/\\.rev\\.1\\.bt2l?\$//')
    [ -n "\$INDEX" ] || { echo "ERROR: no Bowtie2 index (*.rev.1.bt2) found in ${index}" >&2; exit 1; }

    bowtie2 \\
        -p ${task.cpus} \\
        -x \$INDEX \\
        ${io} \\
        ${args} \\
        > /dev/null 2> ${prefix}.bowtie2.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version 2>&1 | head -1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    def outs = meta.single_end ? "${prefix}.host_removed.fastq.gz" : "${prefix}.host_removed_1.fastq.gz ${prefix}.host_removed_2.fastq.gz"
    """
    for f in ${outs}; do echo "" | gzip > \$f; done
    printf '0 reads; of these:\\n0.00%% overall alignment rate\\n' > ${prefix}.bowtie2.log
    printf '"%s":\\n    bowtie2: stub\\n' "${task.process}" > versions.yml
    """
}
