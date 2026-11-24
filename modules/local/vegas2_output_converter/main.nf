// VEGAS2 gene-based result (<id>.vegas2.out) -> MAGMA .genes.out
// (GENE CHR START STOP NSNPS NPARAM N ZSTAT P). P is copied, ZSTAT = -qnorm(P),
// N = meta.num_samples; genes VEGAS2 writes twice keep their first row.
process VEGAS2_OUTPUT_CONVERTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vegas_out)

    output:
    tuple val(meta), path("*.genes.out"), emit: genes_out
    path "versions.yml",                  emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    vegas2_output_converter.py \\
        "${vegas_out}" \\
        ${meta.num_samples ?: 0} \\
        "${prefix}.genes.out"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.genes.out"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
