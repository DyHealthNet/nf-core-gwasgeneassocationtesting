// nMAGMA step 2: both genes of a TOM pair get the union of their eQTL SNPs
process TOM_MAPPING {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(tom_pairs), path(eqtl_pkl)
    path gtf_file

    output:
    tuple val(meta), path("${meta.id}.pkl"), emit: tom_mapping_output
    path "versions.yml",                     emit: versions

    script:
    """
    tom_mapping.py \\
        --tom-pairs "${tom_pairs}" \\
        --eqtl-pkl "${eqtl_pkl}" \\
        --gencode "${gtf_file}" \\
        --output "${meta.id}.pkl"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
