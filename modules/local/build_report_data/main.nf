// Parquet bundle (report_data/) for the Streamlit report in report_app/
process BUILD_REPORT_DATA {
    tag "report_data"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    path(genes_out, stageAs: 'scores/*')
    path(annots,    stageAs: 'annots/*')
    path(manifest)
    path(merge_manifest)
    path(gene_annotation)
    path(gene_types)
    path(gene_exons)
    path(gwas_pval, stageAs: 'gwas/*')   // <gwas_key>.pval of MAGMA_PASCALX_BASELINE_GWAS_CONVERTER
    path(source_pkls, stageAs: 'sources/*')
    path(hic_regions, stageAs: 'hic_regions/*')
    path(tissue_map)
    path(report_order)
    path(bim)

    output:
    path "report_data",  emit: report_data
    path "versions.yml", emit: versions

    script:
    def snp_lists = params.report_snp_lists ? '--snp-lists' : ''
    def workers   = params.report_workers ?: task.cpus
    """
    build_report_data.py \\
        --manifest "${manifest}" \\
        --merge-manifest "${merge_manifest}" \\
        --sources-dir sources \\
        --hic-regions-dir hic_regions \\
        --scores-dir scores \\
        --annots-dir annots \\
        --gene-annotation "${gene_annotation}" \\
        --gene-types "${gene_types}" \\
        --gene-exons "${gene_exons}" \\
        --gwas-dir gwas \\
        --tissue-map "${tissue_map}" \\
        --order "${report_order}" \\
        --bim "${bim}" \\
        --pipeline-version "${workflow.manifest.version}" \\
        --workers ${workers} \\
        ${snp_lists} \\
        --outdir report_data

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        pyarrow: \$(python -c "import pyarrow; print(pyarrow.__version__)")
    END_VERSIONS
    """
}
