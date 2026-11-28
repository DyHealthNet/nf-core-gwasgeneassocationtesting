// Gene annotation (gene_id, chr, start, end, strand, symbol; autosomes) from the GTF,
// for PascalX, mBAT-combo and the report. The report's gene types / exons: REPORT_GENE_INFO
process PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER {
    tag "gene_annotation"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    path gtf

    output:
    path "gene_annotation.tsv", emit: annotation
    path "versions.yml",        emit: versions

    script:
    """
    pascalx_mbat_combo_report_mapping_converter.py \\
        --gtf "${gtf}" \\
        --output gene_annotation.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
