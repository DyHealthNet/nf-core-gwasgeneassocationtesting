// fastBAT, mBAT and mBAT-combo per .annot set from one LD matrix (bin/mbat_combo.py,
// own Python code, no GCTA). The PLINK panel is read directly, only the set SNPs
// The script block is part of the cache key: any change reruns every task
process MBAT_COMBO {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(ma), path(mapping_annot)
    path bfile
    path annotation

    output:
    tuple val(meta), path("*.gene.assoc.mbat"), emit: assoc
    tuple val(meta), path("*.gene_status.tsv"), emit: gene_status
    path "versions.yml",                        emit: versions

    script:
    def args         = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    // bfile: the one checked .bed/.bim/.fam trio (bfileTrio() in the workflow)
    def bfile_prefix = bfile.find { f -> f.name.endsWith('.bed') }.getBaseName()
    """
    # Genes run in forked workers, so BLAS single-threaded
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    mbat_combo.py \\
        --ma "${ma}" \\
        --annot "${mapping_annot}" \\
        --bfile "${bfile_prefix}" \\
        --annotation "${annotation}" \\
        --threads ${task.cpus} \\
        --out "${prefix}.gene.assoc.mbat" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        numpy: \$(python -c 'import numpy; print(numpy.__version__)')
        scipy: \$(python -c 'import scipy; print(scipy.__version__)')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.gene.assoc.mbat"
    touch "${prefix}.gene_status.tsv"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        numpy: \$(python -c 'import numpy; print(numpy.__version__)')
        scipy: \$(python -c 'import scipy; print(scipy.__version__)')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """
}
