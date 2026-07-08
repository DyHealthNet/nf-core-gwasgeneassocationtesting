// Write a small human-readable summary (headline statistics + top-N genes) for
// one gene-scoring result. Runs for every method (MAGMA, baseline, PascalX,
// mBAT-combo) since they all share the MAGMA .genes.out column format.
process SUMMARIZE_GENE_SCORES {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(genes_out)

    output:
    tuple val(meta), path("${meta.id}.summary.txt"), emit: summary
    path "versions.yml",                             emit: versions

    script:
    """
    summarize_gene_scores.py \\
        --input "${genes_out}" \\
        --output "${meta.id}.summary.txt" \\
        --name "${meta.id}" \\
        --top-n ${params.summary_top_n}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
