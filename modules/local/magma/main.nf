// MAGMA (https://ctg.cncr.nl/software/magma) is a licensed binary not available
// in public package registries. The executable must be present in the pipeline's
// bin/ directory. Container is disabled in nextflow.config for this process.
process MAGMA {
    tag "${meta.id}"
    label 'process_high'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(pval_file), path(annot_file)
    path bfile

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    def bfile_prefix      = bfile.find { it.name.endsWith('.bed') }.getBaseName()
    def outfile           = meta.id
    def requested_workers = params.magma_num_workers ?: task.cpus ?: 1
    """
    if [ "${requested_workers}" -gt "${task.cpus}" ]; then
        workers=${task.cpus}
    else
        workers=${requested_workers}
    fi

    mkdir -p temp_annot

    if [ "\$workers" -gt 1 ]; then
        seq 1 \$workers | parallel -j \$workers \\
            magma \\
                --batch {} \$workers \\
                --bfile "${bfile_prefix}" \\
                --pval "${pval_file}" N=${meta.num_samples} \\
                --gene-annot "${annot_file}" \\
                --gene-settings snp-min-maf=${params.magma_maf} prune=${params.magma_prune} \\
                --out "temp_annot/${outfile}"

        magma --merge "temp_annot/${outfile}" --out "${outfile}"
    else
        magma \\
            --bfile "${bfile_prefix}" \\
            --pval "${pval_file}" N=${meta.num_samples} \\
            --gene-annot "${annot_file}" \\
            --gene-settings snp-min-maf=${params.magma_maf} prune=${params.magma_prune} \\
            --out "${outfile}"
    fi

    rm -rf temp_annot

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        magma: \$(magma --version | head -n1 | sed 's/^.*v//' | cut -d ' ' -f 1)
        parallel: \$(parallel --version | head -n1 | sed 's/GNU parallel //g')
    END_VERSIONS
    """
}
