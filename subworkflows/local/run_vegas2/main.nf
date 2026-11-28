//
// VEGAS2 gene scoring: build the vegas2v2 inputs, then run vegas2v2.
//   1. VEGAS2_MAPPING_CONVERTER: GTF -> -glist, reference panel -> reduced -custom panel
//   2. VEGAS2_GWAS_CONVERTER:    normalised GWAS -> -snpandp (all GWAS SNPs, runs alongside 1)
//   3. VEGAS2:                   vegas2v2
//   4. VEGAS2_OUTPUT_CONVERTER:  <id>.vegas2.out -> <id>.genes.out (MAGMA layout)
//
// VEGAS2 builds its own gene windows from the GTF, so it only scores window-only
// rows (no eQTL / Hi-C / TOM mapping), with window = pos_window_up (symmetric).
// Every step publishes to <outdir>/<process name>;
// the .genes.out is emitted but not yet mixed into the meta-analysis/report.
//

include { VEGAS2_MAPPING_CONVERTER } from '../../../modules/local/vegas2_mapping_converter/main'
include { VEGAS2_GWAS_CONVERTER    } from '../../../modules/local/vegas2_gwas_converter/main'
include { VEGAS2                   } from '../../../modules/local/vegas2/main'
include { VEGAS2_OUTPUT_CONVERTER  } from '../../../modules/local/vegas2_output_converter/main'

workflow RUN_VEGAS2 {

    take:
    ch_scoring_input   // channel: [ meta, gwas (normalised), annot ]  - shared by all scoring tools
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]
    gtf_file           // path:    gene annotation GTF
    score_genes        // path:    optional gene list (--score_genes); [] = all genes

    main:
    ch_versions = channel.empty()

    // Tool-specific selection and meta: window-only rows, id magma_* -> vegas2_*
    ch_vegas2_input = ch_scoring_input
        .filter { meta, _pval, _annot ->
            meta.eqtl_id == "SKIP_EQTL" && meta.hic_id == "SKIP_HIC" && meta.tom_id == "SKIP_TOM"
        }
        .map { meta, pval, _annot ->
            [ meta + [ id: meta.id.replace('magma_', 'vegas2_'), window: meta.pos_up ?: '0' ], pval ]
        }

    // Gene list + reduced reference panel
    VEGAS2_MAPPING_CONVERTER(ch_vegas2_input, bfile_trio, gtf_file, score_genes)
    ch_versions = ch_versions.mix(VEGAS2_MAPPING_CONVERTER.out.versions.first())

    // GWAS -> -snpandp (all GWAS SNPs; vegas2v2 ignores those not in the panel)
    VEGAS2_GWAS_CONVERTER(ch_vegas2_input)
    ch_versions = ch_versions.mix(VEGAS2_GWAS_CONVERTER.out.versions.first())

    // [ meta, snpandp, glist, [ ref .bed, .bim, .fam ] ]
    ch_vegas2_run = VEGAS2_GWAS_CONVERTER.out.snpandp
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
