process POSITIONAL_MAPPING {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    val(meta)
    path bim_file
    path gtf_file

    output:
    tuple val(meta), path("${meta.id}.pkl"), emit: positional_mapping_output
    path "versions.yml",                     emit: versions

    script:
    """
    positional_mapping.py \\
        --bim-path ${bim_file} \\
        --gtf-path ${gtf_file} \\
        --pos-window-up ${meta.up} \\
        --pos-window-down ${meta.down} \\
        --output "${meta.id}.pkl"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
