// Baselines without LD correction; meta.method = meanchi2, fisher, minp (Sidak) or meanp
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