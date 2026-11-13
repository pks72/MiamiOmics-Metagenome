// Stacked bar plot of the top-N taxa at one rank.
process TAXA_BARPLOT {
    tag "${profiler}:${rank}"
    label 'process_single'

    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-metagenome:0.9.0'

    input:
    tuple val(profiler), val(rank), path(table)
    path metadata

    output:
    path "${profiler}_${rank}_*", emit: results
    path 'versions.yml'         , emit: versions

    script:
    """
    taxa_barplot.R \\
        --table ${table} \\
        --profiler ${profiler} \\
        --rank ${rank} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --group_col ${params.group_col} \\
        --top_n ${params.barplot_top_n}

    r_versions.R versions.yml "${task.process}" ggplot2
    """

    stub:
    """
    touch ${profiler}_${rank}_barplot.png
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
