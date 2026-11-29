// Raw GWAS -> GCTA COJO .ma (SNP A1 A2 freq b se p N) with the panel's SNP ids, for
// MBAT_COMBO. One task per GWAS and sample size; every mapping of that GWAS reuses it
process MBAT_COMBO_GWAS_CONVERTER {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gwas_file)
    path bim

    output:
    tuple val(meta), path("*.ma"), emit: ma
    path "versions.yml",           emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mbat_combo_gwas_converter.py \\
        --input "${gwas_file}" \\
        --bim "${bim}" \\
        --output "${prefix}.ma" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        numpy: \$(python -c 'import numpy; print(numpy.__version__)')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.ma"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        numpy: \$(python -c 'import numpy; print(numpy.__version__)')
    END_VERSIONS
    """
}
