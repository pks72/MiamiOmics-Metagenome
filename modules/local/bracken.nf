// Re-estimate species (or other rank) abundance from a Kraken2 report with Bracken.
process BRACKEN {
    tag "${meta.id}"
    label 'process_single'

    conda 'bioconda::bracken=3.1'
    container 'quay.io/biocontainers/bracken:3.1--h9948957_0'

    input:
    tuple val(meta), path(kraken_report)
    path db

    output:
    tuple val(meta), path('*.bracken.report.txt'), emit: report
    tuple val(meta), path('*.bracken.tsv')       , emit: tsv
    path 'versions.yml'                          , emit: versions

    script:
    def prefix    = meta.id
    def level     = params.bracken_level
    def threshold = params.bracken_threshold
    """
    # Bracken stops with an error when no taxon at the requested level passes the
    # threshold (e.g. an empty or host-only sample). Write empty outputs instead.
    # The rank code is the third-last column in both the 6-column report and the
    # 8-column --report-minimizer-data report.
    if awk -F '\\t' -v l=${level} -v t=${threshold} '\$(NF-2)==l && \$2>=t {f=1} END {exit !f}' ${kraken_report}; then
        bracken \\
            -d ${db} \\
            -i ${kraken_report} \\
            -o ${prefix}.bracken.tsv \\
            -w ${prefix}.bracken.report.txt \\
            -r ${params.bracken_read_length} \\
            -l ${level} \\
            -t ${threshold}
    else
        echo "WARNING: no ${level}-level taxa with >= ${threshold} reads in ${kraken_report}; writing empty Bracken output" >&2
        printf 'name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads\\n' > ${prefix}.bracken.tsv
        touch ${prefix}.bracken.report.txt
    fi

    ver=\$(bracken -v 2>&1 | grep -oE '[0-9]+\\.[0-9]+(\\.[0-9]+)?' | head -1 || true)
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bracken: \${ver:-unknown}
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    printf '100.00\\t10\\t0\\tR\\t1\\troot\\n100.00\\t10\\t0\\tD\\t2\\t  Bacteria\\n100.00\\t10\\t10\\tS\\t562\\t    Escherichia coli\\n' > ${prefix}.bracken.report.txt
    printf 'name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads\\n' > ${prefix}.bracken.tsv
    printf '"%s":\\n    bracken: stub\\n' "${task.process}" > versions.yml
    """
}
