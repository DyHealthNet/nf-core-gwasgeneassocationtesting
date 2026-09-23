// nMAGMA co-expression network step 2: turn co-expressed gene pairs into a
// SNP-to-gene annotation by propagating eQTL SNPs across those pairs.
//
// For every significant pair (g1, g2) with at least one eQTL SNP between them,
// both genes receive the union of both genes' eQTL SNPs — so a gene with no
// eQTLs of its own inherits its co-expressed partner's, which is the point of
// the network expansion. Emits the same {gene_id: set(snps)} pickle as the
// positional / eQTL / Hi-C steps, so MERGE unions it like any other mapping.
process TOM_MAPPING {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/pandas:1.5.2--pyh1a96a4e_1"

    input:
    tuple val(meta), path(tom_pairs), path(eqtl_pkl)

    output:
    tuple val(meta), path("${meta.id}.pkl"), emit: tom_mapping_output
    path "versions.yml",                     emit: versions

    script:
    """
    tom_mapping.py \\
        --tom-pairs "${tom_pairs}" \\
        --eqtl-pkl "${eqtl_pkl}" \\
        --gencode ${params.gtf_file} \\
        --output "${meta.id}.pkl"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """
}
