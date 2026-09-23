// PascalX gene scoring. Aggregates SNP p-values to gene-level p-values using LD
// from a reference panel. Output is rewritten to the MAGMA .genes.out column
// format so it is interchangeable with the other gene-scoring methods downstream.
//
// Two SNP-to-gene modes, selected with --pascalx_mode:
//   * 'mapping' (default): score exactly the SNP-to-gene assignment the pipeline
//     built (positional + eQTL + Hi-C), handed over as the merged .annot file —
//     the same input MAGMA and mBAT-combo get, so all three are directly
//     comparable on identical SNP sets.
//   * 'native': let PascalX do its own positional-window assignment instead. The
//     workflow then only feeds it window-only samplesheet rows, since PascalX's
//     window logic cannot represent eQTL or Hi-C links.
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
    def mode_arg = params.pascalx_mode == 'mapping' ?
        "--mapping-annot ${mapping_annot}" :
        "--window ${meta.window ?: 0}"
    // cupy replaces numpy for the per-gene linear algebra; the accelerator
    // request is attached in conf/modules.config when params.pascalx_gpu is set.
    def gpu_arg = params.pascalx_gpu ? "--gpu" : ""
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
        ${mode_arg} ${gpu_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        PascalX: \$(python -c "import PascalX; print(getattr(PascalX, '__version__', 'NA'))")
    END_VERSIONS
    """
}
