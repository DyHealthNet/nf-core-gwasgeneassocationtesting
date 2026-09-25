process EQTL_MAPPING {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(eqtl_sumstats)
    path bim
    path lookup    // GTEx v8 variant lookup table (b38 -> b37); [] when not given

    output:
    tuple val(meta), path("${meta.id}.pkl"), emit: eqtl_mapping_output
    path "versions.yml",                     emit: versions

    script:
    def pval_col = params.eqtl_pval_col != null ? "--col_pval ${params.eqtl_pval_col}" : ""
    def tss_col  = params.tss_dist_col  != null ? "--col_distance ${params.tss_dist_col}" : ""
    def pval_arg = meta.pval            ? "--pval ${meta.pval}" : ""
    def tss_arg  = meta.tss             ? "--distance ${meta.tss}" : ""
    def lookup_arg = lookup             ? "--lookup ${lookup}" : ""
    """
    eQTL-mapping.py \\
        -i "${eqtl_sumstats}" \\
        -c_g ${params.gene_id_col} \\
        -c_v ${params.var_id_col} \\
        -o "${meta.id}.pkl" \\
        --bim "${bim}" \\
        ${lookup_arg} \\
        ${pval_col} \\
        ${tss_col} \\
        ${pval_arg} \\
        ${tss_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
