// Build MultiQC custom-content YAMLs for ONE per-trait mapping-overview report:
// pairwise SNP/gene overlap heatmaps + SNPs-per-gene distribution + a summary
// table, comparing the mapping strategies (.annot files) that this trait uses.
process GENERATE_MAPPING_MULTIQC {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // container "https://depot.galaxyproject.org/singularity/mulled-v2-1fa26d1ce03c295fe2fdcf85f46a2924eaffbee4:5c70f114c0aa6f66e5e2c668f2aa09f01d0a7e41-0"

    input:
    tuple val(meta), path(annot_files)
    path magma_manifest

    output:
    tuple val(meta), path("${meta.id}_mqc"), emit: report_dir
    path "versions.yml",                     emit: versions

    script:
    def files_list  = annot_files instanceof List ? annot_files.join(' ') : annot_files
    def group_label = meta.trait ? "--group-label '${meta.trait}'" : ''
    """
    mkdir -p ${meta.id}_mqc

    generate_mapping_multiqc_data.py \\
        --input-files ${files_list} \\
        --manifest ${magma_manifest} \\
        --output-dir ${meta.id}_mqc \\
        ${group_label} \\
        --force

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
