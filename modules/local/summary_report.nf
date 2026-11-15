// Self-contained HTML report with all figures and table previews.
process SUMMARY_REPORT {
    label 'process_single'

    conda 'conda-forge::python=3.12.7'
    container 'quay.io/biocontainers/python:3.12'

    input:
    path inputs, stageAs: 'inputs/*'
    path versions

    output:
    path 'summary_report.html', emit: html
    path 'versions.yml'       , emit: versions

    script:
    """
    make_report.py \\
        --inputs inputs/* \\
        --versions ${versions} \\
        --title "MiamiOmics-Metagenome summary report" \\
        --output summary_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '<html><body>stub</body></html>' > summary_report.html
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
