// Prepare the gene list and the reference panel of VEGAS2 (vegas2v2):
//   1. vegas2_mapping_converter.py subsets the GTF to genes with >= 1 GWAS SNP within
//      +-meta.window bp and writes it as -glist; it also writes the SNP list (GWAS
//      SNPs found in the panel, chr 1-22)
//   2. plink reduces the reference panel to that SNP list; this is the -custom panel.
//      vegas2v2 calls plink once per gene on the panel it gets, so passing the full
//      1000G panel (~25 M variants) would cost hours of re-reading the .bim.
// meta.window (bp) is the same window VEGAS2 passes as -upper/-lower.
// The GWAS -> -snpandp conversion is done by VEGAS2_GWAS_CONVERTER.
process VEGAS2_MAPPING_CONVERTER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gwas_file)
    path bfile          // reference panel: .bed, .bim and .fam
    path gtf
    path score_genes    // optional gene list (--score_genes); [] = all genes

    output:
    tuple val(meta), path("${meta.id}.glist"),             emit: glist
    tuple val(meta), path("${meta.id}_ref.{bed,bim,fam}"), emit: ref_panel
    path "${meta.id}.snplist",                             emit: snplist
    path "versions.yml",                                   emit: versions

    script:
    def prefix       = meta.id
    def bfile_prefix = bfile.find { f -> f.name.endsWith('.bed') }.getBaseName()
    def window       = meta.window ?: 0
    def max_snps     = params.vegas_max_snps ?: 0
    def genes_arg    = score_genes ? "--genes ${score_genes}" : ""
    // plink 1.9 stores every variant ID at the length of the longest one. The 1000G
    // EUR panel (25 M variants, IDs up to 677 characters) needs ~17 GB just for that,
    // so plink gets 90% of the task memory (process_medium: 36 GB).
    def mem_mb       = task.memory ? (task.memory.toMega() * 0.9) as long : 24000
    """
    vegas2_mapping_converter.py \\
        --gwas ${gwas_file} \\
        --bim ${bfile_prefix}.bim \\
        --gtf ${gtf} \\
        --prefix ${prefix} \\
        --window ${window} \\
        --max-snps ${max_snps} \\
        ${genes_arg}

    plink \\
        --bfile ${bfile_prefix} \\
        --extract ${prefix}.snplist \\
        --make-bed \\
        --threads ${task.cpus} \\
        --memory ${mem_mb} \\
        --out ${prefix}_ref

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        plink: \$(plink --version | sed 's/^PLINK v//; s/ .*//')
    END_VERSIONS
    """
}
