//
// VEGAS2 gene scoring: build the vegas2v2 inputs, then run vegas2v2.
//   1. VEGAS2_GWAS_CONVERTER:    raw GWAS -> -snpandp (SNP P, SNP = reference panel id), one per GWAS
//   2. VEGAS2_MAPPING_CONVERTER: GTF -> -glist, reference panel -> reduced -custom panel
//                                (SNP list from the -snpandp of 1)
//   3. VEGAS2:                   vegas2v2
//   4. VEGAS2_OUTPUT_CONVERTER:  <id>.vegas2.out -> <id>.genes.out (MAGMA layout)
//
// VEGAS2 builds its own gene windows from the GTF, so it only scores window-only
// rows (no eQTL / Hi-C / TOM mapping), with window = pos_window_up (symmetric).
// It reads the raw GWAS (own converter), not the merged .annot.
// Every step publishes to <outdir>/<process name>; the main workflow mixes the
// .genes.out into the meta-analysis (GENE_META) and the report.
//

include { VEGAS2_GWAS_CONVERTER    } from '../../../modules/local/vegas2_gwas_converter/main'
include { VEGAS2_MAPPING_CONVERTER } from '../../../modules/local/vegas2_mapping_converter/main'
include { VEGAS2                   } from '../../../modules/local/vegas2/main'
include { VEGAS2_OUTPUT_CONVERTER  } from '../../../modules/local/vegas2_output_converter/main'

workflow RUN_VEGAS2 {

    take:
    ch_rows            // channel: meta  - one per samplesheet row (all mapping strategies)
    ch_gwas_raw        // channel: [ [ id, phenocode: gwas_key ], raw GWAS ]  - one per GWAS
    bim_file           // path:    reference .bim used to match the GWAS SNP ids
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]
    gtf_file           // path:    gene annotation GTF

    main:
    ch_versions = channel.empty()

    // Raw GWAS -> -snpandp, one task per GWAS
    ch_converter_input = ch_gwas_raw
        .map { meta, gwas -> [ meta + [ id: "vegas2_gwas_${meta.phenocode}" ], gwas ] }
    VEGAS2_GWAS_CONVERTER(ch_converter_input, bim_file)
    ch_versions = ch_versions.mix(VEGAS2_GWAS_CONVERTER.out.versions.first())

    // Tool-specific selection and meta: window-only rows, id magma_* -> vegas2_*,
    // each with the -snpandp of its GWAS (by gwas_key)
    ch_vegas2_input = ch_rows
        .filter { meta ->
            meta.eqtl_id == "SKIP_EQTL" && meta.hic_id == "SKIP_HIC" && meta.tom_id == "SKIP_TOM"
        }
        .map { meta ->
            [ meta.gwas_key, meta + [ id: meta.id.replace('magma_', 'vegas2_'), window: meta.pos_up ?: '0' ] ]
        }
        .combine( VEGAS2_GWAS_CONVERTER.out.snpandp.map { meta, snpandp -> [ meta.phenocode, snpandp ] }, by: 0 )
        .map { _key, meta, snpandp -> [ meta, snpandp ] }

    // Gene list + reduced reference panel; only the genes of the row's gene list
    // (samplesheet column score_genes; [] = all genes)
    ch_mapping_converter_input = ch_vegas2_input
        .map { meta, snpandp -> [ meta, snpandp, meta.score_genes_file ? file(meta.score_genes_file) : [] ] }
    VEGAS2_MAPPING_CONVERTER(ch_mapping_converter_input, bfile_trio, gtf_file)
    ch_versions = ch_versions.mix(VEGAS2_MAPPING_CONVERTER.out.versions.first())

    // [ meta, snpandp, glist, [ ref .bed, .bim, .fam ] ]
    ch_vegas2_run = ch_vegas2_input
        .join(VEGAS2_MAPPING_CONVERTER.out.glist)
        .join(VEGAS2_MAPPING_CONVERTER.out.ref_panel)

    VEGAS2(ch_vegas2_run)
    ch_versions = ch_versions.mix(VEGAS2.out.versions.first())

    // vegas2v2 output -> MAGMA .genes.out
    VEGAS2_OUTPUT_CONVERTER(VEGAS2.out.results)
    ch_versions = ch_versions.mix(VEGAS2_OUTPUT_CONVERTER.out.versions.first())

    emit:
    results   = VEGAS2.out.results                    // channel: [ meta, <id>.vegas2.out ]
    genes_out = VEGAS2_OUTPUT_CONVERTER.out.genes_out  // channel: [ meta, <id>.genes.out ]
    versions  = ch_versions                            // channel: versions.yml
}
