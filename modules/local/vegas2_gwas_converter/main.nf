// Convert the normalised GWAS into the -snpandp input of VEGAS2 (vegas2v2):
// "SNP P", no header, all GWAS SNPs (duplicate IDs dropped). Not matched to the
// reference panel: vegas2v2 ignores -snpandp SNPs that are not in the -custom panel.
process VEGAS2_GWAS_CONVERTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gwas_file)

    output:
    tuple val(meta), path("${meta.id}.snpandp"), emit: snpandp
    path "versions.yml",                         emit: versions

    script:
    def prefix   = meta.id
    def max_snps = params.vegas_max_snps ?: 0
    """
    vegas2_gwas_converter.py \\
        --gwas ${gwas_file} \\
        --prefix ${prefix} \\
        --max-snps ${max_snps}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
