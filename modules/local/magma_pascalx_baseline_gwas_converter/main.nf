// Convert a raw GWAS into the GWAS input of MAGMA (--pval), PascalX (load_GWAS), the
// baselines (MEAN_SNP_PVALUE) and the report's SNP p-values (BUILD_REPORT_DATA):
// "SNP P" with header, SNP = the reference panel's own id for the variant (matched by
// chromosome, position and allele pair). Runs once per GWAS (gwas_key) in the main
// workflow; the output is shared by all these consumers and all their rows.
process MAGMA_PASCALX_BASELINE_GWAS_CONVERTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(gwas_file)
    path bim

    output:
    tuple val(meta), path("${meta.phenocode}.pval"), emit: pval
    path "versions.yml",                             emit: versions

    script:
    // Column numbers only as fallback for unrecognised headers; unset ones are left out
    def col_args = [ 'chr-col': params.chr_col, 'pos-col': params.pos_col, 'ref-col': params.ref_col,
                     'alt-col': params.alt_col, 'pval-col': params.norm_pval_col ]
        .findAll { _k, v -> v != null }
        .collect { k, v -> "--${k} ${v}" }
        .join(' ')
    """
    printf "${meta.phenocode}\\t${gwas_file}\\n" > input.tsv
    magma_pascalx_baseline_gwas_converter.py \\
        --input-files input.tsv \\
        --max-workers ${params.normalize_max_workers} \\
        ${col_args} \\
        --max-invalid-fraction ${params.gwas_max_invalid_fraction} \\
        --sep \$'${params.sep}' \\
        --bim ${bim}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
