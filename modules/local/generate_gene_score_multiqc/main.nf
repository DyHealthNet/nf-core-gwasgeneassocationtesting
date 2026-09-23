// Build MultiQC custom-content YAMLs for ONE gene-score comparison report.
// meta.report_type selects the report family:
//   'by_tool'    -> scoring tool fixed, mapping strategies compared (samples = mappings)
//   'by_mapping' -> mapping strategy fixed, scoring tools compared  (samples = tools)
// meta.group_label is the human label of the fixed dimension (used in titles).
process GENERATE_GENE_SCORE_MULTIQC {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // container "https://depot.galaxyproject.org/singularity/mulled-v2-1fa26d1ce03c295fe2fdcf85f46a2924eaffbee4:5c70f114c0aa6f66e5e2c668f2aa09f01d0a7e41-0"

    input:
    tuple val(meta), path(gene_score_files)
    path magma_manifest

    output:
    tuple val(meta), path("${meta.id}_mqc"), emit: report_dir
    path "versions.yml",                     emit: versions

    script:
    def files_list   = gene_score_files instanceof List ? gene_score_files.join(' ') : gene_score_files
    def report_type  = meta.report_type ? "--report-type ${meta.report_type}" : ''
    def group_label  = meta.group_label ? "--group-label '${meta.group_label}'" : ''
    """
    mkdir -p ${meta.id}_mqc

    generate_gene_score_multiqc_data.py \\
        --input-files ${files_list} \\
        --output-dir ${meta.id}_mqc \\
        --manifest ${magma_manifest} \\
        ${report_type} \\
        ${group_label} \\
        --force

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        numpy: \$(python -c "import numpy; print(numpy.__version__)")
    END_VERSIONS
    """
}
