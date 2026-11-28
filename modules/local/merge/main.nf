process MERGE {
    tag "${meta.mapping_id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(pos_pkl), path(eqtl_pkl), path(hic_pkl), path(tom_pkl)
    path gtf_file
    path score_genes   // optional gene list (--score_genes); [] = all genes

    output:
    tuple val(meta), path("${meta.mapping_id}.annot"), emit: final_mapping_output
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

    merge.py \\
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
