//
// SNP-to-gene mapping: one mapping per strategy and setting, merged per samplesheet row
//   1. SNP2GENE_POSITIONAL:  panel SNPs within gene +- window              -> pos_<hash>.pkl
//   2. SNP2GENE_EQTL:        significant eQTL variants per gene            -> eqtl_<hash>.pkl
//   3. SNP2GENE_HIC:         SNPs in Hi-C anchors linked to the gene       -> hic_<hash>.pkl
//                            + the linked regions (report)                 -> hic_<hash>.regions.tsv
//   4. SNP2GENE_TOM_NETWORK: WGCNA co-expression network (nMAGMA step 1)   -> tom_<hash>.signifgenepairs.txt
//                            skipped for a given tom_pairs_file
//      SNP2GENE_TOM:         eQTL SNPs shared across TOM pairs (step 2)    -> tommap_<hash>.pkl
//   5. SNP2GENE_MERGE:       union of a row's mappings                     -> merge_<hash>.annot (MAGMA layout)
//
// Every step is deduplicated by its id (hash of its settings, sigId() in the main workflow),
// so rows sharing a setting share the task. Ids "SKIP_*" mark a strategy a row does not use;
// those enter SNP2GENE_MERGE as an empty input.
// The manifests (<id> -> settings) are written to each step's folder.
//

include { SNP2GENE_POSITIONAL  } from '../../../modules/local/snp2gene_positional/main'
include { SNP2GENE_EQTL        } from '../../../modules/local/snp2gene_eqtl/main'
include { SNP2GENE_HIC         } from '../../../modules/local/snp2gene_hic/main'
include { SNP2GENE_TOM_NETWORK } from '../../../modules/local/snp2gene_tom_network/main'
include { SNP2GENE_TOM         } from '../../../modules/local/snp2gene_tom/main'
include { SNP2GENE_MERGE       } from '../../../modules/local/snp2gene_merge/main'

workflow SNP2GENE {

    take:
    ch_pos_params      // channel: [ id, up, down ]                         - one per positional setting
    ch_eqtl_params     // channel: [ [ id, tissue, pval, tss ], eqtl file ]  - one per eQTL setting
    ch_hic_params      // channel: [ [ id, hic, dist, score, up, down, res, (anchor) ], Hi-C file ]
    ch_tom_params      // channel: [ [ id, expr, threshold, beta, given ], expression or pairs file ]
    ch_tom_map_params  // channel: [ id, tom_id, eqtl_id ]                   - one per TOM x eQTL
    ch_merge_params    // channel: [ mapping_id, pos_id, eqtl_id, hic_id, tommap_id, (score_genes_file) ] - one per mapping
    bim_file           // path:    --bim_file (SNP ids of the mappings)
    gtf_file           // path:    --gtf_file
    gtex_lookup        // path:    GTEx v8 variant lookup table (b38 -> b37); [] when not given

    main:
    ch_versions = channel.empty()

    // ---- Manifests ------------------------------------------------------------
    ch_pos_params
        .filter { meta -> meta.id != "SKIP_POS" }
        .map { meta -> "${meta.id},${meta.up},${meta.down}" }
        .collectFile(name: 'positional_mapping_manifest.csv', storeDir: "${params.outdir}/snp2gene_positional",
                     newLine: true, sort: true, seed: "id,pos_window_up,pos_window_down")

    ch_eqtl_params
        .filter { meta, _f -> meta.id != "SKIP_EQTL" }
        .map { meta, f -> "${meta.id},${meta.tissue},${meta.pval},${meta.tss},${f.name}" }
        .collectFile(name: 'eqtl_mapping_manifest.csv', storeDir: "${params.outdir}/snp2gene_eqtl",
                     newLine: true, sort: true, seed: "id,tissue,pval,tss,original_eqtl_file")

    ch_hic_params
        .filter { meta, _f -> meta.id != "SKIP_HIC" }
        .map { meta, f -> "${meta.id},${meta.hic},${meta.dist},${meta.score},${meta.up},${meta.down},${meta.res},${meta.anchor ?: 'promoter'},${f.name}" }
        .collectFile(name: 'hic_mapping_manifest.csv', storeDir: "${params.outdir}/snp2gene_hic",
                     newLine: true, sort: true,
                     seed: "id,hic_file,hic_max_interaction_distance,min_hic_score,hic_promoter_upstream,hic_promoter_downstream,hic_resolution,hic_anchor,original_hic_file")

    ch_tom_params
        .filter { meta, _f -> meta.id != "SKIP_TOM" }
        .map { meta, f -> "${meta.id},${meta.expr},${meta.threshold},${meta.beta},${f.name}" }
        .collectFile(name: 'tom_manifest.csv', storeDir: "${params.outdir}/snp2gene_tom_network",
                     newLine: true, sort: true, seed: "id,expression_matrix,tom_threshold,tom_beta,original_expression_file")

    ch_merge_manifest = ch_merge_params
        .map { meta -> "${meta.mapping_id},${meta.pos_id},${meta.eqtl_id},${meta.hic_id},${meta.tommap_id}," +
                       "${meta.score_genes_file ? file(meta.score_genes_file).name : ''}" }
        .collectFile(name: 'merged_mappings_manifest.csv', storeDir: "${params.outdir}/snp2gene_merge",
                     newLine: true, sort: true,
                     seed: "mapping_id,positional_mapping_id,eqtl_mapping_id,hic_mapping_id,tom_mapping_id,score_genes")

    // ---- 1. Positional ------------------------------------------------------------
    ch_pos_params.branch { meta ->
        skip: meta.id.startsWith("SKIP")
        run:  true
    }.set { pos_branches }

    ch_pos_active = SNP2GENE_POSITIONAL(pos_branches.run, bim_file, gtf_file).pkl
    ch_versions   = ch_versions.mix(SNP2GENE_POSITIONAL.out.versions.first())
    ch_pos_res    = ch_pos_active.mix(pos_branches.skip.map { meta -> tuple(meta, []) })

    // ---- 2. eQTL ------------------------------------------------------------------
    ch_eqtl_params.branch { row ->
        skip: row[0].id.startsWith("SKIP")
        run:  true
    }.set { eqtl_branches }

    ch_eqtl_active = SNP2GENE_EQTL(eqtl_branches.run, bim_file, gtex_lookup).pkl
    ch_versions    = ch_versions.mix(SNP2GENE_EQTL.out.versions.first())
    ch_eqtl_res    = ch_eqtl_active.mix(eqtl_branches.skip.map { meta, _f -> tuple(meta, []) })

    // ---- 3. Hi-C ------------------------------------------------------------------
    ch_hic_params.branch { row ->
        skip: row[0].id.startsWith("SKIP")
        run:  true
    }.set { hic_branches }

    SNP2GENE_HIC(hic_branches.run, bim_file, gtf_file)
    ch_versions   = ch_versions.mix(SNP2GENE_HIC.out.versions.first())
    ch_hic_active = SNP2GENE_HIC.out.pkl
    ch_hic_res    = ch_hic_active.mix(hic_branches.skip.map { meta, _f -> tuple(meta, []) })

    // ---- 4. TOM: one network per expression matrix, one propagation per TOM x eQTL ----
    ch_tom_params.branch { row ->
        skip:  row[0].id.startsWith("SKIP")
        given: row[0].given     // tom_pairs_file
        run:   true
    }.set { tom_branches }

    ch_tom_pairs = SNP2GENE_TOM_NETWORK(tom_branches.run).tom_pairs.mix(tom_branches.given)
    ch_versions  = ch_versions.mix(SNP2GENE_TOM_NETWORK.out.versions.first())

    ch_tom_map_input = ch_tom_map_params
        .filter { meta -> meta.id != "SKIP_TOM" }
        .map { m -> [ m.tom_id, m ] }
        .combine( ch_tom_pairs.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs -> [ m.eqtl_id, m, pairs ] }
        .combine( ch_eqtl_res.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs, eqtl -> [ m, pairs, eqtl ] }

    ch_tom_active = SNP2GENE_TOM(ch_tom_map_input, gtf_file).pkl
    ch_versions   = ch_versions.mix(SNP2GENE_TOM.out.versions.first())
    ch_tom_res    = ch_tom_active.mix(
        ch_tom_map_params.filter { meta -> meta.id == "SKIP_TOM" }.map { meta -> tuple(meta, []) })

    // ---- 5. Merge: every row gets the results of its four strategies ----------------
    ch_merge_input = ch_merge_params
        .map { m -> [ m.pos_id, m ] }
        .combine( ch_pos_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p -> [ m.eqtl_id, m, p ] }
        .combine( ch_eqtl_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p, e -> [ m.hic_id, m, p, e ] }
        .combine( ch_hic_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p, e, h -> [ m.tommap_id, m, p, e, h ] }
        .combine( ch_tom_res.map { m, f -> [ m.id, f ] }, by: 0 )
        // + the row's gene list (samplesheet column score_genes); [] = all genes
        .map { _id, m, p, e, h, t -> [ m, p, e, h, t, m.score_genes_file ? file(m.score_genes_file) : [] ] }

    SNP2GENE_MERGE(ch_merge_input, gtf_file)
    ch_versions = ch_versions.mix(SNP2GENE_MERGE.out.versions.first())

    emit:
    annot          = SNP2GENE_MERGE.out.annot                                       // channel: [ meta_merge, <mapping_id>.annot ]
    merge_manifest = ch_merge_manifest                                              // path:    merged_mappings_manifest.csv
    source_pkls    = ch_pos_active.mix(ch_eqtl_active, ch_hic_active, ch_tom_active) // channel: [ meta, <id>.pkl ] (report SNP lists)
    hic_regions    = SNP2GENE_HIC.out.regions                                       // channel: [ meta, <id>.regions.tsv ]
    versions       = ch_versions                                                    // channel: versions.yml
}
