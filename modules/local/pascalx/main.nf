// PascalX gene scoring. --pascalx_mode 'mapping' scores the merged .annot (like MAGMA),
// 'native' uses PascalX's own window (window-only rows)
process PASCALX {
    tag "${meta.id}"
    label 'process_xhigh'

    conda "${projectDir}/modules/local/pascalx/environment.yml"

    input:
    // score_genes: the row's gene list (samplesheet column score_genes); [] = all genes
    tuple val(meta), path(gwas_file), path(mapping_annot), path(score_genes)
    path refpanel
    path annotation
    path pascalx_runtime
    path bim       // SNP chromosomes, to count trans SNPs in mapping mode

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    tuple val(meta), path("${meta.id}.trans_snps.tsv"), emit: trans_snps, optional: true
    path "versions.yml",                           emit: versions

    script:
    def mode_arg = params.pascalx_mode == 'mapping' ?
        "--mapping-annot ${mapping_annot} --bim ${bim}" :
        "--window ${meta.window ?: 0}"
    // GPU request is set in conf/modules.config
    def gpu_arg = params.pascalx_gpu ? "--gpu" : ""
    def genes_arg = score_genes ? "--genes ${score_genes}" : ""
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
        ${mode_arg} ${gpu_arg} ${genes_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        PascalX: \$(python -c "import PascalX; print(getattr(PascalX, '__version__', 'NA'))")
    END_VERSIONS
    """
}
