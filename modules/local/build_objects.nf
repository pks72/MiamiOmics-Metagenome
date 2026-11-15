// Per-rank tables + phyloseq / TreeSummarizedExperiment objects from a merged lineage table.
process BUILD_OBJECTS {
    tag "${profiler}"
    label 'process_low'

    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-metagenome:0.9.0'

    input:
    tuple val(profiler), path(table)
    path metadata

    output:
    tuple val(profiler), path("${profiler}_*_table.tsv"), emit: tables
    path "${profiler}_*_taxonomy.tsv"                    , emit: taxonomy
    path "${profiler}_sample_qc.tsv"                     , emit: qc
    path "${profiler}_metadata_used.tsv"                 , emit: metadata
    path "${profiler}_{phyloseq,tse}.rds"                , optional: true, emit: rds
    path 'versions.yml'                                  , emit: versions

    script:
    def ranks = ([params.stats_rank] + params.barplot_ranks.tokenize(',') + params.export_ranks.tokenize(',')).collect { it.trim() }.unique().join(',')
    """
    build_objects.R \\
        --table ${table} \\
        --profiler ${profiler} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --ranks ${ranks} \\
        --object_rank ${params.stats_rank} \\
        --counts ${profiler == 'metaphlan' ? 'false' : 'auto'} \\
        --keep_domains '${params.keep_domains ?: ''}' \\
        --exclude_regex '${params.exclude_taxa_regex ?: ''}'

    r_versions.R versions.yml "${task.process}" phyloseq TreeSummarizedExperiment
    """

    stub:
    """
    for r in phylum genus species; do
        printf 'taxon\\tS1\\n' > ${profiler}_\${r}_table.tsv
        printf 'taxon\\tlineage\\n' > ${profiler}_\${r}_taxonomy.tsv
    done
    printf 'sample\\n' > ${profiler}_sample_qc.tsv
    printf 'sample\\n' > ${profiler}_metadata_used.tsv
    touch ${profiler}_phyloseq.rds ${profiler}_tse.rds
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
