// Meta-analyse one scoring method's results of several GWAS on the same mapping
// (a samplesheet row with a list of GWAS files). Reproduces `magma --meta genes=`
// exactly and works for every method, since all write MAGMA's .genes.out format.
process GENE_META {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(genes_outs, stageAs: 'part?/*')

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    // genes_outs is in the order of the row's GWAS list (see the workflow).
    """
    gene_meta.py \\
        --inputs ${genes_outs.join(' ')} \\
        --out "${meta.id}.genes.out"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
