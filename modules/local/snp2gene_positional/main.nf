// Positional SNP-to-gene mapping: every panel SNP within the gene +- window (strand-aware)
process SNP2GENE_POSITIONAL {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    val(meta)
    path bim_file
    path gtf_file

    output:
    tuple val(meta), path("${meta.id}.pkl"), emit: pkl
    path "versions.yml",                     emit: versions

    script:
    """
    snp2gene_positional.py \\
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
