// nMAGMA step 1: WGCNA TOM from an expression matrix -> gene pairs with TOM >= threshold
// Independent of GWAS and eQTL, so computed once per matrix x beta x threshold
process SNP2GENE_TOM_NETWORK {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(expression_file)

    output:
    tuple val(meta), path("${meta.id}.signifgenepairs.txt"), emit: tom_pairs
    path "${meta.id}.sft.tsv",                               emit: sft, optional: true
    path "versions.yml",                                     emit: versions

    script:
    // Empty beta: snp2gene_tom_network.py picks the power from --tom_rsquared_cut
    def beta_arg = meta.beta ? "--beta ${meta.beta}" : ""
    """
    snp2gene_tom_network.py \\
        --expr "${expression_file}" \\
        --out "${meta.id}.signifgenepairs.txt" \\
        --threshold ${meta.threshold} \\
        --cut-height ${params.tom_cut_height} \\
        --rsquared-cut ${params.tom_rsquared_cut} \\
        --variance-quantile ${params.tom_variance_quantile} \\
        --sft-out "${meta.id}.sft.tsv" \\
        ${beta_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        PyWGCNA: \$(python -c "import PyWGCNA; print(getattr(PyWGCNA, '__version__', 'NA'))")
    END_VERSIONS
    """
}
