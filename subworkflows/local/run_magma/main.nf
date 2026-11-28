//
// MAGMA gene scoring (SNP-wise mean model) on the pipeline's merged mapping.
//   MAGMA: --bfile panel, --pval, --gene-annot merged .annot -> <id>.genes.out
// The --pval (SNP P, SNP = reference panel id) comes from MAGMA_PASCALX_GWAS_CONVERTER,
// which runs once per GWAS in the main workflow (shared with RUN_PASCALX).
//
// MAGMA scores every row (all mapping strategies), so no row filter as in RUN_VEGAS2.
// The .genes.out is the reference format the other tools are converted to.
//

include { MAGMA } from '../../../modules/local/magma/main'

workflow RUN_MAGMA {

    take:
    ch_scoring_input   // channel: [ meta, gwas (normalised), annot ]  - shared by all scoring tools
    ch_pval            // channel: [ [ id, phenocode: gwas_key ], <gwas_key>.pval ]  - one per GWAS
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]

    main:
    ch_versions = channel.empty()

    // [ meta, pval, annot ]: every row gets the --pval of its GWAS (by gwas_key)
    ch_magma_input = ch_scoring_input
        .map { meta, _gwas, annot -> [ meta.gwas_key, meta, annot ] }
        .combine( ch_pval.map { meta, pval -> [ meta.phenocode, pval ] }, by: 0 )
        .map { _key, meta, annot, pval -> [ meta, pval, annot ] }

    MAGMA(ch_magma_input, bfile_trio)
    ch_versions = ch_versions.mix(MAGMA.out.versions.first())

    emit:
    genes_out = MAGMA.out.genes_out   // channel: [ meta, <id>.genes.out ]
    versions  = ch_versions           // channel: versions.yml
}
