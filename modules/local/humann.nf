// Functional profiling with HUMAnN 3 (optional, --run_humann). Re-uses the MetaPhlAn
// profile of the same sample so MetaPhlAn is not run twice. Paired reads are concatenated
// (HUMAnN does not use pairing information).
process HUMANN {
    tag "${meta.id}"
    label 'process_high'

    conda 'bioconda::humann=3.9'
    container 'quay.io/biocontainers/humann:3.9--py312hdfd78af_0'

    input:
    tuple val(meta), path(reads), path(metaphlan_profile)
    path nucleotide_db, stageAs: 'nucleotide_db/*'  // separate folders: the two databases may share a base name
    path protein_db   , stageAs: 'protein_db/*'

    output:
    tuple val(meta), path('*_pathabundance.tsv'), emit: pathabundance
    tuple val(meta), path('*_genefamilies.tsv') , emit: genefamilies
    tuple val(meta), path('*_pathcoverage.tsv') , emit: pathcoverage
    path '*.humann.log'                          , emit: log
    path 'versions.yml'                          , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = meta.id
    """
    cat ${reads} > ${prefix}.concat.fastq.gz
    humann \\
        --input ${prefix}.concat.fastq.gz \\
        --output . \\
        --output-basename ${prefix} \\
        --taxonomic-profile ${metaphlan_profile} \\
        --nucleotide-database ${nucleotide_db} \\
        --protein-database ${protein_db} \\
        --threads ${task.cpus} \\
        --remove-temp-output \\
        --o-log ${prefix}.humann.log \\
        ${args}
    rm -f ${prefix}.concat.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    printf '# Pathway\\t${prefix}_Abundance\\nUNMAPPED\\t10\\nUNINTEGRATED\\t20\\nPWY-0001: stub pathway\\t5\\nPWY-0001: stub pathway|g__Escherichia.s__Escherichia_coli\\t5\\n' > ${prefix}_pathabundance.tsv
    printf '# Gene Family\\t${prefix}_Abundance-RPKs\\nUNMAPPED\\t10\\nUniRef90_A0A000\\t3\\n' > ${prefix}_genefamilies.tsv
    printf '# Pathway\\t${prefix}_Coverage\\nPWY-0001: stub pathway\\t1\\n' > ${prefix}_pathcoverage.tsv
    touch ${prefix}.humann.log
    printf '"%s":\\n    humann: stub\\n' "${task.process}" > versions.yml
    """
}
