// Simple SNP-p-value aggregation baselines: each gene's score is computed from
// the p-values of the SNPs annotated to it, with no LD correction. Which
// aggregation is used comes from meta.method (see params.baseline_methods) —
// 'meanchi2' (MAGMA-lite), 'fisher', 'minp' (Sidak) or 'meanp' (naive mean).
// Several can be enabled at once; each runs as its own task and is reported as
// its own tool. Output uses the MAGMA gene-level format so it is directly
// comparable to the other scoring methods.
process MEAN_SNP_PVALUE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(pval_file), path(annot_file)

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    def outfile = meta.id
    """
    mean_snp_pvalue.py \\
        --pval-file "${pval_file}" \\
        --annot-file "${annot_file}" \\
        --outfile "${outfile}" \\
        --num-samples ${meta.num_samples ?: 0} \\
        --method ${meta.method}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        scipy: \$(python -c "import scipy; print(scipy.__version__)")
    END_VERSIONS
    """
}