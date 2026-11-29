// Convert a raw GWAS into the -snpandp input of VEGAS2 (vegas2v2): "SNP P", no header,
// SNP = the reference panel's own id for the variant (matched by chromosome, position
// and allele pair). One task per GWAS (gwas_key), shared by all VEGAS2 rows of that
// GWAS; VEGAS2_MAPPING_CONVERTER builds its SNP list from the same file.
process VEGAS2_GWAS_CONVERTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(gwas_file)
    path bim

    output:
    tuple val(meta), path("${meta.phenocode}.snpandp"), emit: snpandp
    path "versions.yml",                                emit: versions

    script:
    // Column numbers only as fallback for unrecognised headers; unset ones are left out
    def col_args = [ 'chr-col': params.chr_col, 'pos-col': params.pos_col, 'ref-col': params.ref_col,
                     'alt-col': params.alt_col, 'pval-col': params.norm_pval_col ]
        .findAll { _k, v -> v != null }
        .collect { k, v -> "--${k} ${v}" }
        .join(' ')
    def max_snps = params.vegas_max_snps ?: 0
    """
    vegas2_gwas_converter.py \\
        --gwas ${gwas_file} \\
        --bim ${bim} \\
        --prefix ${meta.phenocode} \\
        --sep \$'${params.sep}' \\
        ${col_args} \\
        --max-invalid-fraction ${params.gwas_max_invalid_fraction} \\
        --max-snps ${max_snps}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
