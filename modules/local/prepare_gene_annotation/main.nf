// Build a gene annotation table (gene_id, chr, start, end, strand, symbol) from
// the GTF. The same table is consumed by PascalX (load_genome) and, after a
// column re-ordering, by mBAT-combo (--mBAT-gene-list).
process PREPARE_GENE_ANNOTATION {
    tag "gene_annotation"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    path gtf

    output:
    path "gene_annotation.tsv", emit: annotation
    path "gene_types.tsv",      emit: gene_types
    path "gene_exons.tsv",      emit: gene_exons
    path "versions.yml",        emit: versions

    script:
    """
    gene_annotation_from_gtf.py \\
        --gtf "${gtf}" \\
        --output gene_annotation.tsv \\
        --types-output gene_types.tsv \\
        --exons-output gene_exons.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
