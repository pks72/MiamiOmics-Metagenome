// Alpha diversity metrics and group tests (Kruskal-Wallis, pairwise Wilcoxon).
process ALPHA_DIVERSITY {
    tag "${profiler}"
    label 'process_single'

    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-metagenome:0.9.0'

    input:
    tuple val(profiler), path(table)
    path metadata

    output:
    tuple val(profiler), path("${profiler}_alpha_diversity.tsv"), emit: alpha
    path "${profiler}_alpha_*"                                  , emit: results
    path 'versions.yml'                                         , emit: versions

    script:
    // MetaPhlAn tables are relative abundances; never treat them as counts
    def counts = profiler == 'metaphlan' ? 'false' : 'auto'
    """
    alpha_diversity.R \\
        --table ${table} \\
        --profiler ${profiler} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --group_col ${params.group_col} \\
        --counts ${counts} \\
        --seed ${params.seed}

    r_versions.R versions.yml "${task.process}" vegan ggplot2
    """

    stub:
    """
    printf 'sample\\tobserved\\tshannon\\n' > ${profiler}_alpha_diversity.tsv
    touch ${profiler}_alpha_diversity.png
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
