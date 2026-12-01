// Union of the SNP-to-gene mappings of one samplesheet row -> MAGMA .annot
process SNP2GENE_MERGE {
    tag "${meta.mapping_id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    // score_genes: the row's gene list (samplesheet column score_genes); [] = all genes
    tuple val(meta), path(pos_pkl), path(eqtl_pkl), path(hic_pkl), path(tom_pkl), path(score_genes)
    path gtf_file

    output:
    tuple val(meta), path("${meta.mapping_id}.annot"), emit: annot
    path "versions.yml",                               emit: versions

    script:
    def genes_arg = score_genes ? "--genes ${score_genes}" : ""
    """
    REAL_FILES=""
    for f in ${pos_pkl} ${eqtl_pkl} ${hic_pkl} ${tom_pkl} "EMPTY_MARKER"; do
        if [ "\$f" != "EMPTY_MARKER" ] && [ -f "\$f" ] && [ -s "\$f" ]; then
            REAL_FILES="\$REAL_FILES \$f"
        fi
    done

    snp2gene_merge.py \\
        -i \$REAL_FILES \\
        -g ${gtf_file} \\
        ${genes_arg} \\
        -o ${meta.mapping_id}.annot

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
