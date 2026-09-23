/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { NORMALIZE                   } from '../modules/local/normalize/main'
include { POSITIONAL_MAPPING          } from '../modules/local/positional_mapping/main'
include { EQTL_MAPPING                } from '../modules/local/eqtl_mapping/main'
include { HIC_MAPPING                 } from '../modules/local/hic_mapping/main'
include { CALCULATE_TOM               } from '../modules/local/calculate_tom/main'
include { TOM_MAPPING                 } from '../modules/local/tom_mapping/main'
include { MERGE                       } from '../modules/local/merge/main'
include { MAGMA                       } from '../modules/local/magma/main'
include { MEAN_SNP_PVALUE             } from '../modules/local/mean_snp_pvalue/main'
include { PREPARE_GENE_ANNOTATION     } from '../modules/local/prepare_gene_annotation/main'
include { BUILD_PASCALX_REFPANEL      } from '../modules/local/build_pascalx_refpanel/main'
include { PASCALX                     } from '../modules/local/pascalx/main'
include { MBAT_COMBO                  } from '../modules/local/mbat_combo/main'
include { SUMMARIZE_GENE_SCORES       } from '../modules/local/summarize_gene_scores/main'
include { GENERATE_MAPPING_MULTIQC    } from '../modules/local/generate_mapping_multiqc/main'
include { GENERATE_GENE_SCORE_MULTIQC } from '../modules/local/generate_gene_score_multiqc/main'
include { MULTIQC                     } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap            } from 'plugin/nf-schema'
include { paramsSummaryMultiqc        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText      } from '../subworkflows/local/utils_nfcore_gwasgeneassociationtesting_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GWASGENEASSOCIATIONTESTING {

    take:
    ch_samplesheet           // channel: raw CSV row maps from splitCsv
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    ch_versions = channel.empty()

    // =========================================================================
    // 1. PARSE SAMPLESHEET
    //    Parse each CSV row into typed meta objects with MD5-based IDs for
    //    deduplication across mapping strategies.
    // =========================================================================

    ch_raw_input = ch_samplesheet.map { row ->
        def pheno       = row.gwas_phenocode?.toString()?.trim()
        def num_samples = row.num_samples?.toString()?.trim()
        def gwas_path   = row.gwas_file?.toString()?.trim()

        if (!pheno || !gwas_path || !num_samples) {
            error "FATAL: Row missing mandatory GWAS data (phenocode, file, or samples).\nOffending row: ${row}"
        }

        def gwas_file = file(gwas_path, checkIfExists: true)

        // --- Positional ---
        def pos_window_up   = row.pos_window_up?.toString()?.trim()
        def pos_window_down = row.pos_window_down?.toString()?.trim()
        def has_pos = pos_window_up && pos_window_down && pos_window_up != "" && pos_window_down != ""
        def pos_id  = "SKIP_POS"
        if (has_pos) {
            pos_id = "pos_${"${pos_window_up}_${pos_window_down}".md5().substring(0, 6)}"
        }

        // --- eQTL ---
        def has_eqtl_file = row.eqtl_tissue_file && row.eqtl_tissue_file.trim() != ""
        def eqtl_id       = "SKIP_EQTL"
        def eqtl_file     = []
        def eqtl_base     = "SKIP_EQTL"
        def pval = ""; def tss = ""
        if (has_eqtl_file) {
            eqtl_file = file(row.eqtl_tissue_file, checkIfExists: true)
            eqtl_base = eqtl_file.simpleName
            pval = row.eqtl_pval_thresh?.toString()?.trim() ?: ""
            tss  = row.eqtl_tss_thresh?.toString()?.trim()  ?: ""
            def eqtl_sig = [eqtl_file.simpleName, pval, tss].findAll { it }.join('_')
            eqtl_id = "eqtl_${eqtl_sig.md5().substring(0, 6)}"
        }

        // --- Hi-C ---
        def has_hic_file = row.hic_path && row.hic_path.trim() != ""
        def hic_id   = "SKIP_HIC"
        def hic_file = []
        def hic_base = "SKIP_HIC"
        def h_dist = ""; def h_score = ""; def h_up = ""; def h_down = ""; def h_res = ""
        if (has_hic_file) {
            hic_file = file(row.hic_path, checkIfExists: true)
            hic_base = hic_file.baseName
            h_dist  = row.hic_max_interaction_distance?.toString()?.trim() ?: ""
            h_score = row.min_hic_score?.toString()?.trim()                ?: ""
            h_up    = row.hic_promoter_upstream?.toString()?.trim()        ?: ""
            h_down  = row.hic_promoter_downstream?.toString()?.trim()      ?: ""
            h_res   = row.hic_resolution?.toString()?.trim()               ?: ""
            def hic_sig = [hic_file.baseName, h_dist, h_score, h_up, h_down, h_res].findAll { it }.join('_')
            hic_id = "hic_${hic_sig.md5().substring(0, 6)}"
        }

        // --- TOM (nMAGMA co-expression network) ---
        // The network step propagates eQTL SNPs across strongly co-expressed
        // gene pairs, so it is only meaningful alongside an eQTL mapping.
        def has_tom_file = row.tom_expression_file && row.tom_expression_file.trim() != ""
        def tom_id     = "SKIP_TOM"
        def tommap_id  = "SKIP_TOM"
        def tom_file   = []
        def tom_base   = "SKIP_TOM"
        def tom_thresh = ""; def tom_beta = ""
        if (has_tom_file) {
            if (eqtl_id == "SKIP_EQTL") {
                error "FATAL: 'tom_expression_file' is set but 'eqtl_tissue_file' is not. The nMAGMA " +
                      "co-expression step expands eQTL SNPs across co-expressed genes, so it needs an " +
                      "eQTL mapping on the same row.\nOffending row: ${row}"
            }
            tom_file   = file(row.tom_expression_file, checkIfExists: true)
            tom_base   = tom_file.simpleName
            tom_thresh = row.tom_threshold?.toString()?.trim() ?: params.tom_threshold.toString()
            tom_beta   = row.tom_beta?.toString()?.trim() ?: ""
            // The TOM itself depends only on the expression matrix and its own
            // parameters, so it is deduplicated separately from the (TOM x eQTL)
            // propagation that actually produces the annotation.
            def tom_sig = [tom_base, tom_thresh, tom_beta].findAll { it }.join('_')
            tom_id      = "tom_${tom_sig.md5().substring(0, 6)}"
            tommap_id   = "tommap_${"${tom_id}_${eqtl_id}".md5().substring(0, 6)}"
        }

        // The TOM id is only appended when the network step is actually active, so
        // mapping ids of existing pos/eQTL/Hi-C runs stay stable (and -resume keeps working).
        def mapping_sig = "${pos_id}_${eqtl_id}_${hic_id}" + (tommap_id != "SKIP_TOM" ? "_${tommap_id}" : "")
        def mapping_id  = "merge_${mapping_sig.md5().substring(0, 6)}"
        def magma_sig   = "${pheno}_${num_samples}_${mapping_id}"
        def magma_id    = "magma_${magma_sig.md5().substring(0, 6)}"

        return [
            meta_normalize: [ id: "normalize_${pheno}", phenocode: pheno ],
            meta_pos:       [ id: pos_id, up: has_pos ? pos_window_up : '0', down: has_pos ? pos_window_down : '0' ],
            meta_eqtl:      [ id: eqtl_id, tissue: eqtl_base, pval: pval, tss: tss ],
            meta_hic:       [ id: hic_id, hic: hic_base, dist: h_dist, score: h_score, up: h_up, down: h_down, res: h_res ],
            meta_tom:       [ id: tom_id, expr: tom_base, threshold: tom_thresh, beta: tom_beta ],
            meta_tom_map:   (tommap_id == "SKIP_TOM"
                              ? [ id: "SKIP_TOM", tom_id: "SKIP_TOM", eqtl_id: "SKIP_TOM" ]
                              : [ id: tommap_id, tom_id: tom_id, eqtl_id: eqtl_id ]),
            meta_merge:     [ mapping_id: mapping_id, pos_id: pos_id, eqtl_id: eqtl_id, hic_id: hic_id,
                              tommap_id: tommap_id ],
            meta_magma:     [ id: magma_id, trait_id: pheno, mapping_id: mapping_id, num_samples: num_samples,
                              pos_id: pos_id, pos_up: has_pos ? pos_window_up : '', pos_down: has_pos ? pos_window_down : '',
                              eqtl_id: eqtl_id, eqtl_tissue: eqtl_base, eqtl_pval: pval, eqtl_tss: tss,
                              hic_id: hic_id, hic_file: hic_base, hic_dist: h_dist, hic_score: h_score,
                              hic_up: h_up, hic_down: h_down, hic_res: h_res,
                              tom_id: tommap_id, tom_expr: tom_base, tom_threshold: tom_thresh, tom_beta: tom_beta ],
            gwas_file: gwas_file,
            eqtl_file: eqtl_file,
            hic_file:  hic_file,
            tom_file:  tom_file
        ]
    }

    ch_normalize_params          = ch_raw_input.map { row -> tuple(row.meta_normalize, row.gwas_file) }.unique()
    ch_positional_mapping_params = ch_raw_input.map { row -> row.meta_pos }.unique()
    ch_eqtl_mapping_params       = ch_raw_input.map { row -> tuple(row.meta_eqtl, row.eqtl_file) }.unique()
    ch_hic_mapping_params        = ch_raw_input.map { row -> tuple(row.meta_hic, row.hic_file) }.unique()
    ch_tom_params                = ch_raw_input.map { row -> tuple(row.meta_tom, row.tom_file) }.unique()
    ch_tom_map_params            = ch_raw_input.map { row -> row.meta_tom_map }.unique()
    ch_merge_params              = ch_raw_input.map { row -> row.meta_merge }.unique()
    ch_magma_params              = ch_raw_input.map { row -> row.meta_magma }.unique()

    // =========================================================================
    // MANIFEST FILES (written to outdir for downstream reference)
    // =========================================================================

    ch_positional_mapping_params
        .filter { it.id != "SKIP_POS" }
        .map { meta -> "${meta.id},${meta.up},${meta.down}" }
        .collectFile(name: 'positional_mapping_manifest.csv', storeDir: "${params.outdir}/pos",
                     newLine: true, sort: true, seed: "id,pos_window_up,pos_window_down")

    ch_eqtl_mapping_params
        .filter { meta, f -> meta.id != "SKIP_EQTL" }
        .map { meta, f -> "${meta.id},${meta.tissue},${meta.pval},${meta.tss},${f.name}" }
        .collectFile(name: 'eqtl_mapping_manifest.csv', storeDir: "${params.outdir}/eqtl",
                     newLine: true, sort: true, seed: "id,tissue,pval,tss,original_eqtl_file")

    ch_hic_mapping_params
        .filter { meta, f -> meta.id != "SKIP_HIC" }
        .map { meta, f -> "${meta.id},${meta.hic},${meta.dist},${meta.score},${meta.up},${meta.down},${meta.res},${f.name}" }
        .collectFile(name: 'hic_mapping_manifest.csv', storeDir: "${params.outdir}/hic",
                     newLine: true, sort: true,
                     seed: "id,hic_file,hic_max_interaction_distance,min_hic_score,hic_promoter_upstream,hic_promoter_downstream,hic_resolution,original_hic_file")

    ch_tom_params
        .filter { meta, f -> meta.id != "SKIP_TOM" }
        .map { meta, f -> "${meta.id},${meta.expr},${meta.threshold},${meta.beta},${f.name}" }
        .collectFile(name: 'tom_manifest.csv', storeDir: "${params.outdir}/tom",
                     newLine: true, sort: true, seed: "id,expression_matrix,tom_threshold,tom_beta,original_expression_file")

    ch_merge_params
        .map { meta -> "${meta.mapping_id},${meta.pos_id},${meta.eqtl_id},${meta.hic_id},${meta.tommap_id}" }
        .collectFile(name: 'merged_mappings_manifest.csv', storeDir: "${params.outdir}/merge",
                     newLine: true, sort: true,
                     seed: "mapping_id,positional_mapping_id,eqtl_mapping_id,hic_mapping_id,tom_mapping_id")

    // A single, pre-sorted CSV string, so sort: true leaves the content as is —
    // but with sort: false collectFile skips its -resume cache and rewrites the
    // file every run, and the new mtime re-runs every MultiQC task consuming it.
    ch_magma_manifest = ch_magma_params
        .collect()
        .map { rows -> buildMagmaManifest(rows) }
        .collectFile(name: 'magma_analyses_manifest.csv', storeDir: "${params.outdir}/magma",
                     newLine: true, sort: true)

    // =========================================================================
    // 2. PRE-PROCESSING & MAPPINGS
    // =========================================================================

    if (!params.bim_file || !params.gtf_file) {
        error "FATAL: Both --bim_file and --gtf_file must be provided for positional and Hi-C mapping."
    }

    def bim_file = file(params.bim_file, checkIfExists: true)
    def gtf_file = file(params.gtf_file, checkIfExists: true)

    NORMALIZE(ch_normalize_params)
    ch_versions = ch_versions.mix(NORMALIZE.out.versions.first())

    // Positional mapping — only run for non-SKIP items
    ch_positional_mapping_params.branch {
        skip: it.id.startsWith("SKIP")
        run:  true
    }.set { pos_branches }

    ch_pos_active = POSITIONAL_MAPPING(pos_branches.run, bim_file, gtf_file).positional_mapping_output
    ch_versions   = ch_versions.mix(POSITIONAL_MAPPING.out.versions.first())
    ch_pos_skip   = pos_branches.skip.map { meta -> tuple(meta, []) }
    ch_pos_res    = ch_pos_active.mix(ch_pos_skip)

    // eQTL mapping — only run for non-SKIP items
    ch_eqtl_mapping_params.branch {
        skip: it[0].id.startsWith("SKIP")
        run:  true
    }.set { eqtl_branches }

    ch_eqtl_active = EQTL_MAPPING(eqtl_branches.run).eqtl_mapping_output
    ch_versions    = ch_versions.mix(EQTL_MAPPING.out.versions.first())
    ch_eqtl_skip   = eqtl_branches.skip.map { meta, f -> tuple(meta, []) }
    ch_eqtl_res    = ch_eqtl_active.mix(ch_eqtl_skip)

    // Hi-C mapping — only run for non-SKIP items
    ch_hic_mapping_params.branch {
        skip: it[0].id.startsWith("SKIP")
        run:  true
    }.set { hic_branches }

    ch_hic_active = HIC_MAPPING(hic_branches.run, bim_file, gtf_file).hic_mapping_output
    ch_versions   = ch_versions.mix(HIC_MAPPING.out.versions.first())
    ch_hic_skip   = hic_branches.skip.map { meta, f -> tuple(meta, []) }
    ch_hic_res    = ch_hic_active.mix(ch_hic_skip)

    // TOM (nMAGMA co-expression network) — two stages: the TOM itself, computed
    // once per expression matrix, then the eQTL-SNP propagation across the
    // co-expressed pairs, computed once per (TOM x eQTL) combination.
    ch_tom_params.branch {
        skip: it[0].id.startsWith("SKIP")
        run:  true
    }.set { tom_branches }

    ch_tom_pairs = CALCULATE_TOM(tom_branches.run).tom_pairs
    ch_versions  = ch_versions.mix(CALCULATE_TOM.out.versions.first())

    ch_tom_map_input = ch_tom_map_params
        .filter { it.id != "SKIP_TOM" }
        .map { m -> [ m.tom_id, m ] }
        .combine( ch_tom_pairs.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs -> [ m.eqtl_id, m, pairs ] }
        .combine( ch_eqtl_res.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs, eqtl -> [ m, pairs, eqtl ] }

    ch_tom_active = TOM_MAPPING(ch_tom_map_input).tom_mapping_output
    ch_versions   = ch_versions.mix(TOM_MAPPING.out.versions.first())
    ch_tom_skip   = ch_tom_map_params.filter { it.id == "SKIP_TOM" }.map { meta -> tuple(meta, []) }
    ch_tom_res    = ch_tom_active.mix(ch_tom_skip)

    // =========================================================================
    // 3. MERGE — join all mapping outputs per unique mapping combination
    // =========================================================================

    ch_merge_input = ch_merge_params
        .map { m -> [ m.pos_id, m ] }
        .combine( ch_pos_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { id, m, p -> [ m.eqtl_id, m, p ] }
        .combine( ch_eqtl_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { id, m, p, e -> [ m.hic_id, m, p, e ] }
        .combine( ch_hic_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { id, m, p, e, h -> [ m.tommap_id, m, p, e, h ] }
        .combine( ch_tom_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { id, m, p, e, h, t -> [ m, p, e, h, t ] }

    MERGE(ch_merge_input)
    ch_versions = ch_versions.mix(MERGE.out.versions.first())

    // =========================================================================
    // 4. GENE SCORING — run enabled methods on normalised GWAS + annotation
    // =========================================================================

    if (!params.run_magma && !params.run_mean_snp_pvalue_baseline && !params.run_pascalx && !params.run_mbat_combo) {
        error "FATAL: At least one gene-scoring method must be enabled. Set --run_magma, --run_mean_snp_pvalue_baseline, --run_pascalx or --run_mbat_combo."
    }

    ch_scoring_input = ch_magma_params
        .map { m -> [ m.trait_id, m ] }
        .combine( NORMALIZE.out.norm_output.map { m, f -> [ m.phenocode, f ] }, by: 0 )
        .map { id, m, gwas -> [ m.mapping_id, m, gwas ] }
        .combine( MERGE.out.final_mapping_output.map { m, f -> [ m.mapping_id, f ] }, by: 0 )
        .map { id, m, gwas, annot -> [ m, gwas, annot ] }

    ch_gene_scores = channel.empty()

    // MAGMA
    if (params.run_magma) {
        ch_bfiles = channel.fromPath("${params.bfile_dir}/*.{bed,bim,fam}").collect()
        MAGMA(ch_scoring_input, ch_bfiles)
        ch_versions   = ch_versions.mix(MAGMA.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MAGMA.out.genes_out)
    }

    // Mean SNP p-value baseline
    if (params.run_mean_snp_pvalue_baseline) {
        ch_baseline_input = ch_scoring_input.map { meta, pval, annot ->
            [ meta + [id: meta.id.replace('magma_', 'baseline_')], pval, annot ]
        }
        MEAN_SNP_PVALUE(ch_baseline_input)
        ch_versions    = ch_versions.mix(MEAN_SNP_PVALUE.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MEAN_SNP_PVALUE.out.genes_out)
    }

    // -------------------------------------------------------------------------
    // PascalX and mBAT-combo do their own (window based) SNP-to-gene assignment,
    // so they run once per trait on the GWAS rather than per mapping combination
    // and do not consume the merged .annot file. Both need a gene annotation
    // derived from the GTF.
    // -------------------------------------------------------------------------

    // Unique (trait, num_samples, raw GWAS file) per trait.
    ch_trait_raw = ch_raw_input
        .map { row -> tuple(row.meta_normalize.phenocode, row.meta_magma.num_samples, row.gwas_file) }
        .unique()

    if (params.run_pascalx || params.run_mbat_combo) {
        PREPARE_GENE_ANNOTATION(gtf_file)
        ch_versions        = ch_versions.mix(PREPARE_GENE_ANNOTATION.out.versions)
        // .first() turns the single-item queue into a value channel so it
        // broadcasts to every per-trait scoring task.
        ch_gene_annotation = PREPARE_GENE_ANNOTATION.out.annotation.first()
    }

    // PascalX
    if (params.run_pascalx) {
        if (params.pascalx_refpanel_dir) {
            ch_pascalx_panel = channel.fromPath(params.pascalx_refpanel_dir, type: 'dir', checkIfExists: true).first()
        }
        else {
            ch_pascalx_bfiles = channel.fromPath("${params.bfile_dir}/*.{bed,bim,fam}").collect()
            BUILD_PASCALX_REFPANEL(ch_pascalx_bfiles)
            ch_versions      = ch_versions.mix(BUILD_PASCALX_REFPANEL.out.versions)
            ch_pascalx_panel = BUILD_PASCALX_REFPANEL.out.refpanel.first()
        }

        // Score the pipeline's SNP-to-gene mapping (positional + eQTL + Hi-C),
        // like MAGMA: one run per (trait x mapping combination).
        ch_pascalx_input = ch_scoring_input.map { meta, pval, annot ->
            [ meta + [ id: meta.id.replace('magma_', 'pascalx_') ], pval, annot ]
        }

        PASCALX(ch_pascalx_input, ch_pascalx_panel, ch_gene_annotation)
        ch_versions    = ch_versions.mix(PASCALX.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(PASCALX.out.genes_out)
    }

    // mBAT-combo
    if (params.run_mbat_combo) {
        ch_mbat_bfiles = channel.fromPath("${params.bfile_dir}/*.{bed,bim,fam}").collect()

        // Score the pipeline's .annot mapping (pos+eQTL+Hi-C): one run per
        // (trait x mapping), from the raw GWAS (for effect sizes) + the .annot.
        ch_mbat_input = ch_magma_params
            .map { m -> [ m.trait_id, m ] }
            .combine( ch_trait_raw.map { trait, _n, raw -> [ trait, raw ] }, by: 0 )
            .map { _trait, m, raw -> [ m.mapping_id, m, raw ] }
            .combine( MERGE.out.final_mapping_output.map { mm, f -> [ mm.mapping_id, f ] }, by: 0 )
            .map { _id, m, raw, annot -> [ m + [ id: m.id.replace('magma_', 'mbat_') ], raw, annot ] }

        MBAT_COMBO(ch_mbat_input, ch_mbat_bfiles, ch_gene_annotation)
        ch_versions    = ch_versions.mix(MBAT_COMBO.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MBAT_COMBO.out.genes_out)
    }

    // Per-method summary file (top genes + headline statistics) for every result.
    SUMMARIZE_GENE_SCORES(ch_gene_scores)
    ch_versions = ch_versions.mix(SUMMARIZE_GENE_SCORES.out.versions.first())

    // =========================================================================
    // 5. MULTIQC DATA GENERATION
    // =========================================================================

    ch_all_annot_files = MERGE.out.final_mapping_output
        .map { meta, annot -> annot }
        .collect()

    GENERATE_MAPPING_MULTIQC(ch_all_annot_files, ch_magma_manifest.collect())
    ch_versions = ch_versions.mix(GENERATE_MAPPING_MULTIQC.out.versions.first())

    ch_gene_scores_by_trait = ch_gene_scores
        .map { meta, genes_out ->
            def trait_id = meta.trait_id ?: meta.id
            [ [id: trait_id], genes_out ]
        }
        .groupTuple()

    GENERATE_GENE_SCORE_MULTIQC(ch_gene_scores_by_trait, ch_magma_manifest.collect())
    ch_versions = ch_versions.mix(GENERATE_GENE_SCORE_MULTIQC.out.versions.first())

    // =========================================================================
    // 6. MULTIQC REPORT (nf-core module)
    // =========================================================================

    def ch_multiqc_files = channel.empty()
    ch_multiqc_files = ch_multiqc_files.mix(GENERATE_MAPPING_MULTIQC.out.mapping_mqc_files.flatten())
    ch_multiqc_files = ch_multiqc_files.mix(
        GENERATE_GENE_SCORE_MULTIQC.out.gene_score_mqc_files.map { meta, files -> files }.flatten()
    )

    def ch_collated_versions = softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:     'nf_core_gwasgeneassociationtesting_software_mqc_versions.yml',
            sort:     true,
            newLine:  true
        )
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)

    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))

    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'gwasgeneassociationtesting'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    gene_scores    = ch_gene_scores
    mappings       = MERGE.out.final_mapping_output
    versions       = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Build the dynamic MAGMA manifest CSV, keeping only columns that have at least
// one non-empty, non-SKIP value across all rows.
def buildMagmaManifest(rows) {
    def headers = ["id", "trait_id", "num_samples", "mapping_id",
                   "pos_up", "pos_down",
                   "eqtl_tissue", "eqtl_pval", "eqtl_tss",
                   "hic_file", "hic_dist", "hic_score", "hic_up", "hic_down", "hic_res",
                   "tom_expr", "tom_threshold", "tom_beta"]
    def active = headers.findAll { h -> rows.any { r -> isValidManifestValue(r[h]) } }
    // Rows arrive in channel-emission order, which varies between runs. Sorting
    // keeps the file content stable, so collectFile's cache hits on -resume and
    // the manifest is not rewritten (a new mtime would re-run its consumers).
    def lines  = [active.join(',')] + rows.collect { r ->
        active.collect { h -> isValidManifestValue(r[h]) ? r[h] : '' }.join(',')
    }.sort()
    return lines.join('\n')
}

def isValidManifestValue(v) {
    v != null && v.toString().trim() != '' && v != 'NONE' && !v.toString().startsWith('SKIP_')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
