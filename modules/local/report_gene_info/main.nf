// Gene types (all genes) and merged exons from the GTF, only for the Streamlit report
// (BUILD_REPORT_DATA). The gene annotation itself: PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER
process REPORT_GENE_INFO {
    tag "report_gene_info"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    path gtf

    output:
    path "gene_types.tsv", emit: gene_types
    path "gene_exons.tsv", emit: gene_exons
    path "versions.yml",   emit: versions

    script:
    """
    report_gene_info.py \\
        --gtf "${gtf}" \\
        --types-output gene_types.tsv \\
        --exons-output gene_exons.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
