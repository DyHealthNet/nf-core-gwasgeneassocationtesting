// PascalX gene scoring. Aggregates SNP p-values to gene-level p-values using LD
// from a reference panel. PascalX scores exactly the SNP-to-gene assignment
// produced by the pipeline (positional + eQTL + Hi-C) via load_mapping — the
// mapping .annot file is always supplied, like MAGMA. Output is rewritten to the
// MAGMA .genes.out column format so it is interchangeable with the other
// gene-scoring methods downstream.
process PASCALX {
    tag "${meta.id}"
    label 'process_xhigh'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gwas_file), path(mapping_annot)
    path refpanel
    path annotation

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    """
    pascalx_score.py \\
        --refpanel-prefix "${refpanel}/EUR" \\
        --annotation "${annotation}" \\
        --gwas "${gwas_file}" \\
        --out "${meta.id}" \\
        --num-samples ${meta.num_samples ?: 0} \\
        --maf ${params.pascalx_maf} \\
        --varcutoff ${params.pascalx_varcutoff} \\
        --parallel ${task.cpus} \\
        --mapping-annot ${mapping_annot}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        PascalX: \$(python -c "import PascalX; print(getattr(PascalX, '__version__', 'NA'))")
    END_VERSIONS
    """
}
