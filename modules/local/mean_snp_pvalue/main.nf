// Computes a very simple mean p-value for each Gene by averaging the p-values of all SNPs that are annotated to that gene. This is
// intended as a very simple baseline for comparison to the more complex gene-level p-values computed by other methods. The output 
// format is the same as the MAGMA gene-level output, so that it can be easily compared to the MAGMA results.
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
        --num-samples ${meta.num_samples ?: 0}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        scipy: \$(python -c "import scipy; print(scipy.__version__)")
    END_VERSIONS
    """
}