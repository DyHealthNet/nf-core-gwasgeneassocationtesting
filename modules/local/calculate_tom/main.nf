// nMAGMA co-expression network step 1: compute a WGCNA topological overlap
// matrix (TOM) from a tissue expression matrix and extract the strongly
// co-expressed gene pairs (TOM >= threshold).
//
// Runs once per unique (expression matrix x beta x threshold) combination — the
// TOM is independent of the GWAS and of the eQTL settings, and it is the
// expensive half of the network step (a ~11k-gene TOM is a dense 11k x 11k
// matrix), so it is deliberately separated from TOM_MAPPING to be computed once
// and reused across every trait and eQTL configuration that references it.
process CALCULATE_TOM {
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
    // beta is optional: when the samplesheet leaves it empty, calculate_TOM.py
    // picks the lowest power whose signed scale-free fit -sign(slope) * R^2
    // reaches the cutoff, and stops when none does.
    def beta_arg = meta.beta ? "--beta ${meta.beta}" : ""
    """
    calculate_TOM.py \\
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
