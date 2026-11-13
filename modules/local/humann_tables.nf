// Join, renormalise and split (community vs stratified) HUMAnN tables.
process HUMANN_TABLES {
    tag "${type}"
    label 'process_low'

    conda "${moduleDir}/../../containers/environment.yml"
    container 'ghcr.io/pks72/miamiomics-metagenome:0.9.0'

    input:
    tuple val(type), val(samples), path(files, stageAs: 'humann/*/*')
    path metadata

    output:
    path "humann_${type}_*", emit: results
    path 'versions.yml'    , emit: versions

    script:
    def drop = params.humann_drop_special ? '--drop_special' : ''
    """
    humann_tables.R \\
        --files ${files.join(',')} \\
        --samples ${samples.join(',')} \\
        --type ${type} \\
        --units ${params.humann_units} \\
        ${drop} \\
        --metadata ${metadata} \\
        --sample_col ${params.sample_col} \\
        --group_col ${params.group_col}

    r_versions.R versions.yml "${task.process}" ggplot2
    """

    stub:
    """
    printf 'feature\\n' > humann_${type}_joined.tsv
    printf 'feature\\n' > humann_${type}_${params.humann_units}_unstratified.tsv
    printf 'feature\\n' > humann_${type}_${params.humann_units}_stratified.tsv
    printf '"%s":\\n    r-base: stub\\n' "${task.process}" > versions.yml
    """
}
