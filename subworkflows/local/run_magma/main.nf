//
// MAGMA gene scoring (SNP-wise mean model) on the pipeline's merged mapping.
//   1. MAGMA_GWAS_CONVERTER: raw GWAS -> --pval (SNP P, SNP = reference panel id), one per GWAS
//   2. MAGMA:                --bfile panel, --pval, --gene-annot merged .annot -> <id>.genes.out
//
// MAGMA scores every row (all mapping strategies), so no row filter as in RUN_VEGAS2.
// The .genes.out is the reference format the other tools are converted to.
//

include { MAGMA_GWAS_CONVERTER } from '../../../modules/local/magma_gwas_converter/main'
include { MAGMA                } from '../../../modules/local/magma/main'

workflow RUN_MAGMA {

    take:
    ch_scoring_input   // channel: [ meta, gwas (normalised), annot ]  - shared by all scoring tools
    ch_gwas_raw        // channel: [ [ id, phenocode: gwas_key ], raw GWAS ]  - one per GWAS
    bim_file           // path:    reference .bim used to match the GWAS SNP ids
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]

    main:
    ch_versions = channel.empty()

    // Raw GWAS -> MAGMA --pval, one task per GWAS
    ch_converter_input = ch_gwas_raw
        .map { meta, gwas -> [ meta + [ id: "magma_gwas_${meta.phenocode}" ], gwas ] }
    MAGMA_GWAS_CONVERTER(ch_converter_input, bim_file)
    ch_versions = ch_versions.mix(MAGMA_GWAS_CONVERTER.out.versions.first())

    // [ meta, pval, annot ]: every row gets the --pval of its GWAS (by gwas_key)
    ch_magma_input = ch_scoring_input
        .map { meta, _gwas, annot -> [ meta.gwas_key, meta, annot ] }
        .combine( MAGMA_GWAS_CONVERTER.out.pval.map { meta, pval -> [ meta.phenocode, pval ] }, by: 0 )
        .map { _key, meta, annot, pval -> [ meta, pval, annot ] }

    MAGMA(ch_magma_input, bfile_trio)
    ch_versions = ch_versions.mix(MAGMA.out.versions.first())

    emit:
    pval      = MAGMA_GWAS_CONVERTER.out.pval   // channel: [ meta, <gwas_key>.pval ]
    genes_out = MAGMA.out.genes_out             // channel: [ meta, <id>.genes.out ]
    versions  = ch_versions                     // channel: versions.yml
}
