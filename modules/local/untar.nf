// Unpack a database tarball (.tar.gz / .tgz) into a directory.
process UNTAR {
    tag "${name}"
    label 'process_single'

    conda 'conda-forge::tar=1.35'
    container 'quay.io/biocontainers/python:3.12'

    input:
    tuple val(name), path(archive)

    output:
    tuple val(name), path("${dbname}"), emit: untar
    path 'versions.yml'               , emit: versions

    script:
    dbname = archive.name.replaceAll(/\.(tar\.gz|tgz|tar)$/, '')
    """
    mkdir -p tmp_untar ${dbname}
    case "${archive}" in
        *.gz|*.tgz) tar -xzf ${archive} -C tmp_untar ;;
        *)          tar -xf  ${archive} -C tmp_untar ;;
    esac
    # If the archive holds a single top-level folder, use its content directly
    if [ \$(ls -A tmp_untar | wc -l) -eq 1 ] && [ -d "tmp_untar/\$(ls -A tmp_untar)" ]; then
        mv tmp_untar/*/* ${dbname}/
    else
        mv tmp_untar/* ${dbname}/
    fi
    rm -rf tmp_untar

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tar: \$(tar --version 2>&1 | head -1 | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    dbname = archive.name.replaceAll(/\.(tar\.gz|tgz|tar)$/, '')
    """
    mkdir -p ${dbname}
    printf '"%s":\\n    tar: stub\\n' "${task.process}" > versions.yml
    """
}
