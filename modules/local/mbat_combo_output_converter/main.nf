// One p-value column of the MBAT_COMBO table -> MAGMA .genes.out: P_mBATcombo (mbat_combo_),
// P_fastBAT (fastbat_) or P_mBAT (mbat_), chosen by ext.args; nothing is recomputed
process MBAT_COMBO_OUTPUT_CONVERTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(assoc)
    path annotation

    output:
    tuple val(meta), path("*.genes.out"), emit: genes_out
    path "versions.yml",                  emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mbat_combo_output_converter.py \\
        --input "${assoc}" \\
        --annotation "${annotation}" \\
        --out "${prefix}" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        scipy: \$(python -c 'import scipy; print(scipy.__version__)')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.genes.out"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        scipy: \$(python -c 'import scipy; print(scipy.__version__)')
    END_VERSIONS
    """
}
