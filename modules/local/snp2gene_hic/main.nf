// Hi-C SNP-to-gene mapping (H-MAGMA): gene -> SNP pickle for SNP2GENE_MERGE and the Hi-C
// regions each gene is linked to (report track plot), both from one pass over the Hi-C file.
// The regions are always written, so --report_snp_lists does not change this task's cache key
process SNP2GENE_HIC {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    // container "https://depot.galaxyproject.org/singularity/mulled-v2-1fa26d1ce03c295fe2fdcf85f46a2924eaffbee4:5c70f114c0aa6f66e5e2c668f2aa09f01d0a7e41-0"

    input:
    tuple val(meta), path(hic_path)
    path bim_file
    path gtf_file

    output:
    tuple val(meta), path("${meta.id}.pkl"),         emit: pkl
    tuple val(meta), path("${meta.id}.regions.tsv"), emit: regions
    path "versions.yml",                             emit: versions

    script:
    def score_col_arg            = params.hic_score_col     ? "--hic-score-col ${params.hic_score_col}"               : ""
    def min_hic_score_arg        = meta.score               ? "--min-hic-score ${meta.score}"                          : ""
    def max_interaction_dist_arg = meta.dist                ? "--max-interaction-distance ${meta.dist}"                : ""
    def promoter_upstream_arg    = meta.up                  ? "--promoter-upstream ${meta.up}"                         : ""
    def promoter_downstream_arg  = meta.down                ? "--promoter-downstream ${meta.down}"                     : ""
    def resolution_arg           = meta.res                 ? "--hic-resolution ${meta.res}"                           : ""
    def anchor_arg               = meta.anchor              ? "--anchor ${meta.anchor}"                                : ""
    """
    snp2gene_hic.py \\
        --hic-path "${hic_path}" \\
        --bim-path "${bim_file}" \\
        --gtf-path "${gtf_file}" \\
        --output-path "${meta.id}.pkl" \\
        --regions-output "${meta.id}.regions.tsv" \\
        --hic-chrom1-col "${params.hic_chrom1_col}" \\
        --hic-start1-col "${params.hic_start1_col}" \\
        --hic-end1-col   "${params.hic_end1_col}" \\
        --hic-chrom2-col "${params.hic_chrom2_col}" \\
        --hic-start2-col "${params.hic_start2_col}" \\
        --hic-end2-col   "${params.hic_end2_col}" \\
        ${score_col_arg} \\
        ${min_hic_score_arg} \\
        ${max_interaction_dist_arg} \\
        ${promoter_upstream_arg} \\
        ${promoter_downstream_arg} \\
        ${resolution_arg} \\
        ${anchor_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
