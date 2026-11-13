// Taxonomic classification of reads with Kraken2; keeps the per-sample report.
process KRAKEN2 {
    tag "${meta.id}"
    label 'process_high'

    conda 'bioconda::kraken2=2.17.2'
    container 'quay.io/biocontainers/kraken2:2.17.2--pl5321h3be2455_0'

    input:
    tuple val(meta), path(reads)
    path db

    output:
    tuple val(meta), path('*.kraken2.report.txt'), emit: report
    tuple val(meta), path('*.kraken2.output.txt.gz'), optional: true, emit: classified
    path 'versions.yml', emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = meta.id
    def paired = meta.single_end ? '' : '--paired'
    def output = params.kraken2_save_output ? "--output ${prefix}.kraken2.output.txt" : '--output /dev/null'
    """
    kraken2 \\
        --db ${db} \\
        --threads ${task.cpus} \\
        --report ${prefix}.kraken2.report.txt \\
        ${output} \\
        ${paired} \\
        ${args} \\
        ${reads}
    if [ -f ${prefix}.kraken2.output.txt ]; then gzip ${prefix}.kraken2.output.txt; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$(kraken2 --version 2>&1 | head -1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    printf ' 50.00\\t10\\t10\\tU\\t0\\tunclassified\\n 50.00\\t10\\t0\\tR\\t1\\troot\\n 50.00\\t10\\t0\\tD\\t2\\t  Bacteria\\n 50.00\\t10\\t10\\tS\\t562\\t    Escherichia coli\\n' > ${prefix}.kraken2.report.txt
    printf '"%s":\\n    kraken2: stub\\n' "${task.process}" > versions.yml
    """
}
