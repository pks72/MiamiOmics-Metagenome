// Marker-gene taxonomic profiling with MetaPhlAn 4 (optional, --run_metaphlan).
process METAPHLAN {
    tag "${meta.id}"
    label 'process_high'

    conda 'bioconda::metaphlan=4.1.1'
    container 'quay.io/biocontainers/metaphlan:4.1.1--pyhdfd78af_0'

    input:
    tuple val(meta), path(reads)
    path db

    output:
    tuple val(meta), path('*.metaphlan_profile.txt'), emit: profile
    tuple val(meta), path('*.mapout.bz2')           , emit: mapout
    path 'versions.yml'                             , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = meta.id
    def input  = meta.single_end ? "${reads[0]}" : "${reads[0]},${reads[1]}"
    def detect = params.metaphlan_index ? "INDEX=${params.metaphlan_index}" : """
    # Auto-detect the index: the mpa_latest file written by 'metaphlan --install', else the
    # only *.pkl in the folder; refuse to guess when several are present
    PKLS=\$(find -L ${db} -name '*.pkl' | sort)
    if [ -s ${db}/mpa_latest ]; then
        INDEX=\$(head -1 ${db}/mpa_latest | tr -d '[:space:]')
    elif [ \$(echo "\$PKLS" | grep -c .) -eq 1 ]; then
        INDEX=\$(basename "\$PKLS" .pkl)
    else
        echo "ERROR: cannot pick a MetaPhlAn index in ${db} (found: \$PKLS); set --metaphlan_index" >&2; exit 1
    fi"""
    """
    ${detect}
    metaphlan \\
        ${input} \\
        --input_type fastq \\
        --nproc ${task.cpus} \\
        --bowtie2db ${db} \\
        --index \$INDEX \\
        --bowtie2out ${prefix}.mapout.bz2 \\
        --sample_id ${prefix} \\
        -o ${prefix}.metaphlan_profile.txt \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        metaphlan: \$(metaphlan --version 2>&1 | awk '{print \$3}')
    END_VERSIONS
    """

    stub:
    def prefix = meta.id
    """
    printf '#mpa_vJun23_CHOCOPhlAnSGB_202403\\n#clade_name\\tNCBI_tax_id\\trelative_abundance\\tadditional_species\\nk__Bacteria\\t2\\t100.0\\t\\nk__Bacteria|p__Bacillota|c__Bacilli|o__Lactobacillales|f__Lactobacillaceae|g__Lactobacillus|s__Lactobacillus_gasseri\\t2|1239|91061|186826|33958|1578|1596\\t100.0\\t\\n' > ${prefix}.metaphlan_profile.txt
    echo "" | bzip2 > ${prefix}.mapout.bz2
    printf '"%s":\\n    metaphlan: stub\\n' "${task.process}" > versions.yml
    """
}
