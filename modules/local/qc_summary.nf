// Per-sample read counts through QC (fastp) and host removal (Bowtie2).
process QC_SUMMARY {
    label 'process_single'

    conda 'conda-forge::python=3.12.7'
    container 'python:3.12-slim'

    input:
    path fastp_json, stageAs: 'fastp/*'
    path bowtie2_log, stageAs: 'bowtie2/*'

    output:
    path 'qc_read_summary.tsv', emit: tsv
    path 'versions.yml'       , emit: versions

    script:
    """
    qc_summary.py --fastp fastp/ --bowtie2 bowtie2/ --output qc_read_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\treads_raw\\treads_after_qc\\treads_after_host_removal\\n' > qc_read_summary.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
