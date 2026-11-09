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

    conda "${projectDir}/modules/local/pascalx/environment.yml"

    input:
    tuple val(meta), path(gwas_file), path(mapping_annot)
    path refpanel
    path annotation
    path pascalx_runtime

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
    def gpu_check = params.pascalx_gpu ? '''
    if [ -n "${CONDA_PREFIX:-}" ] && [ -d "$CONDA_PREFIX/targets/x86_64-linux" ]; then
        export CUDA_PATH="$CONDA_PREFIX/targets/x86_64-linux"
    fi
    python -c 'import cupy; assert int(cupy.arange(4).sum().get()) == 6; print("CuPy GPU check passed")'
    ''' : ''
    """
    if [ -n "\${CONDA_PREFIX:-}" ]; then export PATH="\$CONDA_PREFIX/bin:\$PATH"; fi
    export PYTHONPATH="\$PWD/pascalx_runtime:\${PYTHONPATH:-}"
    export LD_LIBRARY_PATH="\$PWD/pascalx_runtime/lib:\${LD_LIBRARY_PATH:-}"
    ${gpu_check}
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
