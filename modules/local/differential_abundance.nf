// Differential abundance between groups (ALDEx2 for counts, CLR + rank tests otherwise).
process DIFFERENTIAL_ABUNDANCE {
    tag "${profiler}"
    label 'process_low'

    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-metagenome:0.9.0'

    input:
    tuple val(profiler), path(table)
    path metadata

    output:
    path "${profiler}_*"  , emit: results
    path 'versions.yml'   , emit: versions

    script:
    // MetaPhlAn tables are relative abundances; never treat them as counts
    def counts = profiler == 'metaphlan' ? 'false' : 'auto'
    """
    differential_abundance.R \\
        --table ${table} \\
        --profiler ${profiler} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --group_col ${params.group_col} \\
        --counts ${counts} \\
        --method ${params.da_method} \\
        --min_rel ${params.min_rel_abundance} \\
        --min_prev ${params.min_prevalence} \\
        --mc_samples ${params.aldex_mc_samples} \\
        --fdr ${params.da_fdr} \\
        --seed ${params.seed}

    r_versions.R versions.yml "${task.process}" ALDEx2 ggplot2
    """

    stub:
    """
    printf 'feature\\tcontrast\\tmethod\\teffect_size\\tp\\tq\\tsignificant\\n' > ${profiler}_differential_abundance.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
