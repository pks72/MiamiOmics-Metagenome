// Beta diversity (Bray-Curtis, Jaccard, robust Aitchison), PCoA, PERMANOVA and PERMDISP.
process BETA_DIVERSITY {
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
    def covariates = params.covariates ? "--covariates '${params.covariates}'" : ''
    def strata     = params.strata_col ? "--strata_col '${params.strata_col}'" : ''
    """
    beta_diversity.R \\
        --table ${table} \\
        --profiler ${profiler} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --group_col ${params.group_col} \\
        ${covariates} ${strata} \\
        --distances ${params.beta_distances} \\
        --min_rel ${params.min_rel_abundance} \\
        --min_prev ${params.min_prevalence} \\
        --n_perm ${params.n_perm} \\
        --seed ${params.seed}

    r_versions.R versions.yml "${task.process}" vegan permute ggplot2
    """

    stub:
    """
    printf 'distance\\tterm\\tR2\\tp\\n' > ${profiler}_permanova.tsv
    touch ${profiler}_bray_pcoa.png
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
