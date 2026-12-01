//
// PascalX gene scoring (chi2sum):
//   1. PASCALX_COMPILE:              compile the vendored PascalX (assets/pascalx-79ecec6.tar.gz)
//   2. PASCALX_REFPANEL_CONVERTER:   PLINK panel -> PascalX reference panel (LD); skipped
//                                    when --pascalx_refpanel_dir points to a panel built before
//   3. PASCALX:                      score the genes -> <id>.genes.out (MAGMA layout)
// The GWAS (SNP P, SNP = reference panel id) comes from MAGMA_PASCALX_BASELINE_GWAS_CONVERTER,
// which runs once per GWAS in the main workflow (shared with RUN_MAGMA).
//
// --pascalx_mode
//   mapping: every row; the gene SNP sets are the merged .annot (like MAGMA), trans SNPs
//            are left out (listed in <id>.trans_snps.tsv)
//   native:  window-only rows; PascalX's own window gene +- pos_window_up (symmetric,
//            checked in the main workflow); .annot and .bim are staged but not read
//

include { PASCALX_COMPILE            } from '../../../modules/local/pascalx_compile/main'
include { PASCALX_REFPANEL_CONVERTER } from '../../../modules/local/pascalx_refpanel_converter/main'
include { PASCALX                    } from '../../../modules/local/pascalx/main'

workflow RUN_PASCALX {

    take:
    ch_mapping_input   // channel: [ meta, annot ]  - one per samplesheet row, merged .annot
    ch_pval            // channel: [ [ id, phenocode: gwas_key ], <gwas_key>.pval ]  - one per GWAS
    bfile_trio         // list:    reference panel [ .bed, .bim, .fam ]; [] with --pascalx_refpanel_dir
    bim_file           // path:    --bim_file, SNP chromosomes for the trans-SNP count when there is no bfile_trio
    gene_annotation    // channel: gene_annotation.tsv (value channel, PASCALX_MBAT_COMBO_REPORT_MAPPING_CONVERTER)

    main:
    ch_versions = channel.empty()

    // Compiled PascalX, put on PYTHONPATH by the tasks below
    PASCALX_COMPILE(file("${projectDir}/assets/pascalx-79ecec6.tar.gz", checkIfExists: true))
    ch_runtime = PASCALX_COMPILE.out.runtime.first()

    // Reference panel: reuse a given one, else build it from the PLINK panel
    if (params.pascalx_refpanel_dir) {
        ch_panel = channel.fromPath(params.pascalx_refpanel_dir, type: 'dir', checkIfExists: true).first()
    }
    else {
        PASCALX_REFPANEL_CONVERTER(bfile_trio, ch_runtime)
        ch_versions = ch_versions.mix(PASCALX_REFPANEL_CONVERTER.out.versions)
        ch_panel    = PASCALX_REFPANEL_CONVERTER.out.refpanel.first()
    }

    // Tool-specific selection and meta: id magma_* -> pascalx_*
    if (params.pascalx_mode == 'mapping') {
        // Score the merged .annot of every row, like MAGMA
        ch_rows = ch_mapping_input
            .map { meta, annot ->
                [ meta + [ id: meta.id.replace('magma_', 'pascalx_') ], annot ]
            }
    }
    else {
        // Window-only rows (TOM needs eQTL, so it is excluded too) with PascalX's own window
        ch_rows = ch_mapping_input
            .filter { meta, _annot ->
                meta.eqtl_id == "SKIP_EQTL" && meta.hic_id == "SKIP_HIC"
            }
            .map { meta, annot ->
                [ meta + [ id: meta.id.replace('magma_', 'pascalx_'), window: meta.pos_up ?: '0' ], annot ]
            }
    }

    // [ meta, pval, annot, gene list ]: every row gets the converted GWAS of its gwas_key and
    // its gene list (samplesheet column score_genes; [] = all genes)
    ch_pascalx_input = ch_rows
        .map { meta, annot -> [ meta.gwas_key, meta, annot ] }
        .combine( ch_pval.map { meta, pval -> [ meta.phenocode, pval ] }, by: 0 )
        .map { _key, meta, annot, pval ->
            [ meta, pval, annot, meta.score_genes_file ? file(meta.score_genes_file) : [] ]
        }

    // SNP chromosomes for the trans-SNP count; the panel's .bim when there is one
    def pascalx_bim = bfile_trio ? bfile_trio.find { f -> f.name.endsWith('.bim') } : bim_file

    PASCALX(ch_pascalx_input, ch_panel, gene_annotation, ch_runtime, pascalx_bim)
    ch_versions = ch_versions.mix(PASCALX.out.versions.first())

    emit:
    genes_out  = PASCALX.out.genes_out    // channel: [ meta, <id>.genes.out ]
    trans_snps = PASCALX.out.trans_snps   // channel: [ meta, <id>.trans_snps.tsv ] (mapping mode)
    versions   = ch_versions              // channel: versions.yml
}
