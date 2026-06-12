process GENERATE_MAPPING_MULTIQC {
    tag "mapping_multiqc"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "https://depot.galaxyproject.org/singularity/mulled-v2-1fa26d1ce03c295fe2fdcf85f46a2924eaffbee4:5c70f114c0aa6f66e5e2c668f2aa09f01d0a7e41-0"

    input:
    path annot_files
    path magma_manifest

    output:
    path "mapping_mqc/*.yaml", emit: mapping_mqc_files
    path "versions.yml",       emit: versions

    script:
    """
    mkdir -p mapping_mqc

    generate_mapping_multiqc_data.py \\
        --input-files ${annot_files} \\
        --manifest ${magma_manifest} \\
        --output-dir mapping_mqc \\
        --force

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
