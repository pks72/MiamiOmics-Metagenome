// Merge per-sample Kraken2 / Bracken / MetaPhlAn reports into one lineage x sample table.
process MERGE_PROFILES {
    tag "${profiler}"
    label 'process_single'

    conda 'conda-forge::python=3.12.7'
    container 'quay.io/biocontainers/python:3.12'

    input:
    tuple val(profiler), val(samples), path(reports, stageAs: 'reports/*/*')

    output:
    tuple val(profiler), path("${profiler}.lineage_table.tsv"), emit: table
    path "${profiler}.sample_summary.tsv"                      , emit: summary
    path 'versions.yml'                                        , emit: versions

    script:
    """
    merge_profiles.py \\
        --profiler ${profiler} \\
        --reports ${reports.join(' ')} \\
        --samples ${samples.join(' ')} \\
        --outprefix ${profiler}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        merge_profiles.py: \$(merge_profiles.py --version | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    """
    printf 'lineage\\t${samples.join('\\t')}\\n' > ${profiler}.lineage_table.tsv
    printf 'sample\\tprofiler\\tunit\\tclassified\\tunclassified\\tn_lineages\\n' > ${profiler}.sample_summary.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
