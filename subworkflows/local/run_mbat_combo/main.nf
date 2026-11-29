//
// mBAT-combo, fastBAT and mBAT gene scoring on the pipeline's merged mapping:
//   1. MBAT_COMBO_GWAS_CONVERTER:   raw GWAS -> GCTA COJO .ma (SNP A1 A2 freq b se p N,
//                                   SNP = reference panel id), one per GWAS x sample size
//   2. MBAT_COMBO:                  fastBAT, mBAT and mBAT-combo per .annot set from one LD
//                                   matrix -> <id>.gene.assoc.mbat (all three p-values)
//   3. MBAT_COMBO_OUTPUT_CONVERTER: one p-value column -> <tool>_<hash>.genes.out (MAGMA layout),
//                                   once per reported tool
//
// MBAT_COMBO always computes all three; --run_mbat_combo / --run_fastbat / --run_mbat only
// choose which columns are written as .genes.out (prefix mbat_combo_ / fastbat_ / mbat_,
// all in <outdir>/mbat_combo_output_converter) and into which of <outdir>/mbat_combo,
// fastbat, mbat the original MBAT_COMBO output is copied (conf/modules.config).
// The MBAT_COMBO id stays mbat_combo_<hash> whichever are reported, so -resume reuses it.
// The tool is the part of an id before the last '_' (idTool(); the hash has no '_').
// Reads the raw GWAS (the .ma needs effect sizes, SE and frequencies), not a SNP P file.
//

include { MBAT_COMBO_GWAS_CONVERTER   } from '../../../modules/local/mbat_combo_gwas_converter/main'
include { MBAT_COMBO                  } from '../../../modules/local/mbat_combo/main'
include { MBAT_COMBO_OUTPUT_CONVERTER } from '../../../modules/local/mbat_combo_output_converter/main'

workflow RUN_MBAT_COMBO {

    take:
    ch_mapping_input   // channel: [ meta + ma_id, annot ]  - one per samplesheet row, merged .annot;
                       //          ma_id = id of the .ma of the row's GWAS x sample size (maId())
    ch_gwas_raw        // channel: [ [ id, phenocode: gwas_key ], raw GWAS ]  - one per GWAS
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]
    gene_annotation    // channel: gene_annotation.tsv (value channel)

    main:
    ch_versions = channel.empty()
    def bim     = bfile_trio.find { f -> f.name.endsWith('.bim') }

    // Raw GWAS -> .ma, one task per GWAS x sample size (shared by all mappings of it)
    ch_ma_input = ch_mapping_input
        .map { meta, _annot -> [ meta.gwas_key, [ id: meta.ma_id, num_samples: meta.num_samples ] ] }
        .unique()
        .combine( ch_gwas_raw.map { meta, gwas -> [ meta.phenocode, gwas ] }, by: 0 )
        .map { _key, ma_meta, gwas -> [ ma_meta, gwas ] }
    MBAT_COMBO_GWAS_CONVERTER(ch_ma_input, bim)
    ch_versions = ch_versions.mix(MBAT_COMBO_GWAS_CONVERTER.out.versions.first())

    // [ meta, ma, annot ]: every row with the .ma of its GWAS x sample size, id magma_* -> mbat_combo_*
    // (ma_id is dropped again, it only serves this join)
    ch_mbat_input = ch_mapping_input
        .map { meta, annot -> [ meta.ma_id, meta, annot ] }
        .combine( MBAT_COMBO_GWAS_CONVERTER.out.ma.map { ma_meta, ma -> [ ma_meta.id, ma ] }, by: 0 )
        .map { _id, meta, annot, ma ->
            def row = meta.findAll { k, _v -> k != 'ma_id' }
            [ row + [ id: row.id.replace('magma_', 'mbat_combo_') ], ma, annot ]
        }

    MBAT_COMBO(ch_mbat_input, bfile_trio, gene_annotation)
    ch_versions = ch_versions.mix(MBAT_COMBO.out.versions.first())

    // [ tool prefix, p-value column of the .gene.assoc.mbat ] per reported tool
    def mbat_tools = []
    if (params.run_mbat_combo) { mbat_tools << [ 'mbat_combo', 'P_mBATcombo' ] }
    if (params.run_fastbat)    { mbat_tools << [ 'fastbat',    'P_fastBAT' ] }
    if (params.run_mbat)       { mbat_tools << [ 'mbat',       'P_mBAT' ] }

    ch_genesout_input = MBAT_COMBO.out.assoc
        .combine( channel.fromList(mbat_tools) )
        .map { meta, assoc, tool, pcol ->
            [ meta + [ id: meta.id.replace('mbat_combo_', "${tool}_"), p_column: pcol ], assoc ]
        }
    MBAT_COMBO_OUTPUT_CONVERTER(ch_genesout_input, gene_annotation)
    ch_versions = ch_versions.mix(MBAT_COMBO_OUTPUT_CONVERTER.out.versions.first())

    emit:
    genes_out   = MBAT_COMBO_OUTPUT_CONVERTER.out.genes_out   // channel: [ meta, <tool>_<hash>.genes.out ]
    assoc       = MBAT_COMBO.out.assoc                        // channel: [ meta, <id>.gene.assoc.mbat ]
    gene_status = MBAT_COMBO.out.gene_status                  // channel: [ meta, <id>.gene_status.tsv ]
    versions    = ch_versions                                 // channel: versions.yml
}
