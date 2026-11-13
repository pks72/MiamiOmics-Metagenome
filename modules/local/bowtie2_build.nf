// Build a Bowtie2 index from a host genome FASTA (only when --host_fasta is given).
process BOWTIE2_BUILD {
    tag "${fasta.name}"
    label 'process_medium'

    conda 'bioconda::bowtie2=2.5.5'
    container 'quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2'

    input:
    path fasta

    output:
    path 'bowtie2'     , emit: index
    path 'versions.yml', emit: versions

    script:
    """
    mkdir bowtie2
    bowtie2-build --threads ${task.cpus} ${fasta} bowtie2/host > bowtie2_build.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version 2>&1 | head -1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    """
    mkdir bowtie2
    touch bowtie2/host.1.bt2 bowtie2/host.2.bt2 bowtie2/host.3.bt2 bowtie2/host.4.bt2 bowtie2/host.rev.1.bt2 bowtie2/host.rev.2.bt2
    printf '"%s":\\n    bowtie2: stub\\n' "${task.process}" > versions.yml
    """
}
