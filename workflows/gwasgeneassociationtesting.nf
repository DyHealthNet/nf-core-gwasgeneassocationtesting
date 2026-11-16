/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { NORMALIZE                   } from '../modules/local/normalize/main'
include { POSITIONAL_MAPPING          } from '../modules/local/positional_mapping/main'
include { EQTL_MAPPING                } from '../modules/local/eqtl_mapping/main'
include { HIC_MAPPING                 } from '../modules/local/hic_mapping/main'
include { HIC_REGIONS                 } from '../modules/local/hic_regions/main'
include { CALCULATE_TOM               } from '../modules/local/calculate_tom/main'
include { TOM_MAPPING                 } from '../modules/local/tom_mapping/main'
include { MERGE                       } from '../modules/local/merge/main'
include { MAGMA                       } from '../modules/local/magma/main'
include { MEAN_SNP_PVALUE             } from '../modules/local/mean_snp_pvalue/main'
include { GENE_META                   } from '../modules/local/gene_meta/main'
include { PREPARE_GENE_ANNOTATION     } from '../modules/local/prepare_gene_annotation/main'
include { BUILD_PASCALX_REFPANEL      } from '../modules/local/build_pascalx_refpanel/main'
include { BUILD_PASCALX               } from '../modules/local/build_pascalx/main'
include { PASCALX                     } from '../modules/local/pascalx/main'
include { PREPARE_MA                  } from '../modules/local/prepare_ma/main'
include { MBAT_COMBO                  } from '../modules/local/mbat_combo/main'
include { MBAT_TO_GENESOUT            } from '../modules/local/mbat_to_genesout/main'
include { BUILD_REPORT_DATA           } from '../modules/local/build_report_data/main'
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
    _outdir

    main:

    ch_versions = channel.empty()

    // =========================================================================
    // 1. PARSE SAMPLESHEET
    //    Ids are hashes of all settings of a step (sigId), so equal ids = shared
    //    step; rows with several GWAS files are scored per GWAS and combined by
    //    GENE_META
    // =========================================================================

    ch_parsed_rows = ch_samplesheet.map { row ->
        def pheno      = row.gwas_phenocode?.toString()?.trim()
        def gwas_paths = parseList(row.gwas_file)
        def ns         = parseList(row.num_samples)

        if (!pheno || !gwas_paths || !ns) {
            error "FATAL: Row missing mandatory GWAS data (phenocode, file, or samples).\nOffending row: ${row}"
        }
        if (gwas_paths.size() != ns.size()) {
            error "FATAL: Row '${pheno}' lists ${gwas_paths.size()} GWAS file(s) but ${ns.size()} sample " +
                  "size(s); give one num_samples per GWAS file, in the same order."
        }
        ns.each { n ->
            if (!(n ==~ /\d+/) || (n as long) < 1) {
                error "FATAL: Row '${pheno}': num_samples must be positive integers, got '${n}'."
            }
        }

        def gwas_files  = gwas_paths.collect { path -> file(path, checkIfExists: true) }
        def gwas_keys   = gwas_files.collect { f -> gwasKey(f) }
        def is_meta     = gwas_files.size() > 1
        // The same study twice would count its evidence twice in GENE_META
        def repeated = gwas_files.collect { f -> canonicalPath(f) }.countBy { f -> f }.findAll { _f, k -> k > 1 }
        if (repeated) {
            error "FATAL: Row '${pheno}' lists the GWAS file(s) ${repeated.keySet().collect { f -> f.tokenize('/')[-1] }} " +
                  "more than once; a meta-analysis needs each study once."
        }
        // [ id, signature ] of every id of the row, checked across rows by checkSamplesheet()
        def sigs = gwas_files.withIndex().collect { f, i -> [ gwas_keys[i], canonicalPath(f) ] }
        def num_samples = is_meta ? ns.collect { n -> n as long }.sum().toString() : ns[0]
        // GWAS name for the report
        def gwas_name = row.gwas_label?.toString()?.trim() ?:
            gwas_files.collect { f -> gwasBaseName(f) }.join('+')

        // --- Positional ---
        def pos_window_up   = row.pos_window_up?.toString()?.trim() ?: ''
        def pos_window_down = row.pos_window_down?.toString()?.trim() ?: ''
        if ((pos_window_up as boolean) != (pos_window_down as boolean)) {
            error "FATAL: Row '${pheno}' sets only one of 'pos_window_up' / 'pos_window_down'; " +
                  "positional mapping needs both (0 for no extension)."
        }
        def has_pos = pos_window_up && pos_window_down
        def pos_id  = "SKIP_POS"
        if (has_pos) {
            def pos_sig = sigOf(up: pos_window_up, down: pos_window_down)
            pos_id = sigId('pos', pos_sig)
            sigs << [ pos_id, pos_sig ]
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
            def eqtl_sig = sigOf(file: canonicalPath(eqtl_file), pval: pval, tss: tss)
            eqtl_id = sigId('eqtl', eqtl_sig)
            sigs << [ eqtl_id, eqtl_sig ]
        } else {
            warnOrphans(row, pheno, ['eqtl_pval_thresh', 'eqtl_tss_thresh'], "'eqtl_tissue_file'")
        }

        // --- Hi-C ---
        def has_hic_file = row.hic_path && row.hic_path.trim() != ""
        def hic_id   = "SKIP_HIC"
        def hic_file = []
        def hic_base = "SKIP_HIC"
        def h_dist = ""; def h_score = ""; def h_up = ""; def h_down = ""; def h_res = ""; def h_anchor = ""
        if (has_hic_file) {
            hic_file = file(row.hic_path, checkIfExists: true)
            hic_base = hic_file.baseName
            h_dist  = row.hic_max_interaction_distance?.toString()?.trim() ?: ""
            h_score = row.min_hic_score?.toString()?.trim()                ?: ""
            h_up    = row.hic_promoter_upstream?.toString()?.trim()        ?: ""
            h_down  = row.hic_promoter_downstream?.toString()?.trim()      ?: ""
            h_res   = row.hic_resolution?.toString()?.trim()               ?: ""
            h_anchor = row.hic_anchor?.toString()?.trim()?.toLowerCase()    ?:
                       params.hic_anchor?.toString()?.trim()?.toLowerCase() ?: ""
            def hic_sig = sigOf(file: canonicalPath(hic_file), dist: h_dist, score: h_score, up: h_up,
                                down: h_down, res: h_res, anchor: h_anchor ?: 'promoter')
            hic_id = sigId('hic', hic_sig)
            sigs << [ hic_id, hic_sig ]
            // Only non-default anchors go into the meta (manifest column, labels)
            if (h_anchor == "promoter") h_anchor = ""
        } else {
            warnOrphans(row, pheno, ['hic_max_interaction_distance', 'min_hic_score', 'hic_promoter_upstream',
                    'hic_promoter_downstream', 'hic_resolution', 'hic_anchor'], "'hic_path'")
        }

        // --- TOM (nMAGMA co-expression network, needs eQTL on the same row) ---
        def tom_expr_path  = row.tom_expression_file?.toString()?.trim() ?: ''
        def tom_pairs_path = row.tom_pairs_file?.toString()?.trim() ?: ''
        if (tom_expr_path && tom_pairs_path) {
            error "FATAL: Row '${pheno}' sets both 'tom_expression_file' and 'tom_pairs_file'; " +
                  "give one of them."
        }
        def has_tom_file = (tom_expr_path || tom_pairs_path) as boolean
        def tom_given    = tom_pairs_path as boolean
        def tom_id     = "SKIP_TOM"
        def tommap_id  = "SKIP_TOM"
        def tom_file   = []
        def tom_base   = "SKIP_TOM"
        def tom_thresh = ""; def tom_beta = ""
        if (has_tom_file) {
            if (eqtl_id == "SKIP_EQTL") {
                error "FATAL: a TOM network is set but 'eqtl_tissue_file' is not. The nMAGMA " +
                      "co-expression step expands eQTL SNPs across co-expressed genes, so it needs an " +
                      "eQTL mapping on the same row.\nOffending row: ${row}"
            }
            tom_file   = file(tom_given ? tom_pairs_path : tom_expr_path, checkIfExists: true)
            tom_base   = tom_file.simpleName
            // Threshold and beta only apply to CALCULATE_TOM
            if (tom_given) {
                warnOrphans(row, pheno, ['tom_threshold', 'tom_beta'], "'tom_expression_file' (a given pairs file is used as is)")
            }
            tom_thresh = tom_given ? "" : (row.tom_threshold?.toString()?.trim() ?: params.tom_threshold.toString())
            tom_beta   = tom_given ? "" : (row.tom_beta?.toString()?.trim() ?: "")
            // TOM is deduplicated apart from the TOM x eQTL propagation
            def tom_sig = sigOf(mode: tom_given ? 'pairs' : 'expression', file: canonicalPath(tom_file),
                                threshold: tom_thresh, beta: tom_beta)
            tom_id      = sigId('tom', tom_sig)
            def tommap_sig = sigOf(tom: tom_id, eqtl: eqtl_id)
            tommap_id   = sigId('tommap', tommap_sig)
            sigs << [ tom_id, tom_sig ] << [ tommap_id, tommap_sig ]
        } else {
            warnOrphans(row, pheno, ['tom_threshold', 'tom_beta'], "'tom_expression_file' or 'tom_pairs_file'")
        }

        if (!has_pos && eqtl_id == "SKIP_EQTL" && hic_id == "SKIP_HIC") {
            error "FATAL: Row '${pheno}' has no SNP-to-gene mapping. Set pos_window_up and pos_window_down, " +
                  "eqtl_tissue_file and/or hic_path."
        }

        def mapping_sig = sigOf(pos: pos_id, eqtl: eqtl_id, hic: hic_id, tom: tommap_id)
        def mapping_id  = sigId('merge', mapping_sig)
        def magma_sig   = sigOf(trait: pheno, gwas: gwas_files.collect { f -> canonicalPath(f) }.join(';'),
                                n: ns.join(';'), mapping: mapping_id)
        def magma_id    = sigId('magma', magma_sig)
        sigs << [ mapping_id, mapping_sig ] << [ magma_id, magma_sig ]

        return [
            pheno:          pheno,
            is_meta:        is_meta,
            ns:             ns,
            gwas_keys:      gwas_keys,
            meta_pos:       [ id: pos_id, up: has_pos ? pos_window_up : '0', down: has_pos ? pos_window_down : '0' ],
            meta_eqtl:      [ id: eqtl_id, tissue: eqtl_base, pval: pval, tss: tss ],
            meta_hic:       [ id: hic_id, hic: hic_base, dist: h_dist, score: h_score, up: h_up, down: h_down, res: h_res ] +
                            (h_anchor ? [ anchor: h_anchor ] : [:]),
            meta_tom:       [ id: tom_id, expr: tom_base, threshold: tom_thresh, beta: tom_beta, given: tom_given ],
            meta_tom_map:   (tommap_id == "SKIP_TOM"
                              ? [ id: "SKIP_TOM", tom_id: "SKIP_TOM", eqtl_id: "SKIP_TOM" ]
                              : [ id: tommap_id, tom_id: tom_id, eqtl_id: eqtl_id ]),
            meta_merge:     [ mapping_id: mapping_id, pos_id: pos_id, eqtl_id: eqtl_id, hic_id: hic_id,
                              tommap_id: tommap_id ],
            meta_magma:     [ id: magma_id, trait_id: pheno, mapping_id: mapping_id, num_samples: num_samples,
                              gwas_key: is_meta ? '' : gwas_keys[0],
                              pos_id: pos_id, pos_up: has_pos ? pos_window_up : '', pos_down: has_pos ? pos_window_down : '',
                              eqtl_id: eqtl_id, eqtl_tissue: eqtl_base, eqtl_pval: pval, eqtl_tss: tss,
                              hic_id: hic_id, hic_file: hic_base, hic_dist: h_dist, hic_score: h_score,
                              hic_up: h_up, hic_down: h_down, hic_res: h_res,
                              tom_id: tommap_id, tom_expr: tom_base, tom_threshold: tom_thresh, tom_beta: tom_beta ] +
                            (h_anchor ? [ hic_anchor: h_anchor ] : [:]),
            gwas_files: gwas_files,
            gwas_name: gwas_name,
            sigs:      sigs,
            eqtl_file: eqtl_file,
            hic_file:  hic_file,
            tom_file:  tom_file
        ]
    }

    // Every process reads ch_raw_input, so checkSamplesheet stops before any task starts
    ch_raw_input = ch_parsed_rows.toList().flatMap { rows ->
        def linked = linkMetaParts(rows)
        checkSamplesheet(linked)
        linked
    }

    // One normalisation per GWAS file
    ch_normalize_params          = ch_raw_input
        .flatMap { row -> [ row.gwas_keys, row.gwas_files ].transpose() }
        .map { key, f -> tuple([ id: "normalize_${key}", phenocode: key ], f) }
        .unique()
    ch_positional_mapping_params = ch_raw_input.map { row -> row.meta_pos }.unique()
    ch_eqtl_mapping_params       = ch_raw_input.map { row -> tuple(row.meta_eqtl, row.eqtl_file) }.unique()
    ch_hic_mapping_params        = ch_raw_input.map { row -> tuple(row.meta_hic, row.hic_file) }.unique()
    ch_tom_params                = ch_raw_input.map { row -> tuple(row.meta_tom, row.tom_file) }.unique()
    ch_tom_map_params            = ch_raw_input.map { row -> row.meta_tom_map }.unique()
    ch_merge_params              = ch_raw_input.map { row -> row.meta_merge }.unique()
    ch_magma_params              = ch_raw_input.flatMap { row -> row.scoring_units }.unique()
    // Results shown in the reports (single rows and meta-analyses)
    ch_result_params             = ch_raw_input.map { row -> row.meta_magma }.unique()
    ch_meta_requests             = ch_raw_input.map { row -> row.meta_request }.filter { req -> req }.unique()

    // =========================================================================
    // MANIFEST FILES
    // =========================================================================

    ch_positional_mapping_params
        .filter { meta -> meta.id != "SKIP_POS" }
        .map { meta -> "${meta.id},${meta.up},${meta.down}" }
        .collectFile(name: 'positional_mapping_manifest.csv', storeDir: "${params.outdir}/pos",
                     newLine: true, sort: true, seed: "id,pos_window_up,pos_window_down")

    ch_eqtl_mapping_params
        .filter { meta, _f -> meta.id != "SKIP_EQTL" }
        .map { meta, f -> "${meta.id},${meta.tissue},${meta.pval},${meta.tss},${f.name}" }
        .collectFile(name: 'eqtl_mapping_manifest.csv', storeDir: "${params.outdir}/eqtl",
                     newLine: true, sort: true, seed: "id,tissue,pval,tss,original_eqtl_file")

    ch_hic_mapping_params
        .filter { meta, _f -> meta.id != "SKIP_HIC" }
        .map { meta, f -> "${meta.id},${meta.hic},${meta.dist},${meta.score},${meta.up},${meta.down},${meta.res},${meta.anchor ?: 'promoter'},${f.name}" }
        .collectFile(name: 'hic_mapping_manifest.csv', storeDir: "${params.outdir}/hic",
                     newLine: true, sort: true,
                     seed: "id,hic_file,hic_max_interaction_distance,min_hic_score,hic_promoter_upstream,hic_promoter_downstream,hic_resolution,hic_anchor,original_hic_file")

    ch_tom_params
        .filter { meta, _f -> meta.id != "SKIP_TOM" }
        .map { meta, f -> "${meta.id},${meta.expr},${meta.threshold},${meta.beta},${f.name}" }
        .collectFile(name: 'tom_manifest.csv', storeDir: "${params.outdir}/tom",
                     newLine: true, sort: true, seed: "id,expression_matrix,tom_threshold,tom_beta,original_expression_file")

    ch_merge_manifest = ch_merge_params
        .map { meta -> "${meta.mapping_id},${meta.pos_id},${meta.eqtl_id},${meta.hic_id},${meta.tommap_id}" }
        .collectFile(name: 'merged_mappings_manifest.csv', storeDir: "${params.outdir}/merge",
                     newLine: true, sort: true,
                     seed: "mapping_id,positional_mapping_id,eqtl_mapping_id,hic_mapping_id,tom_mapping_id")

    // sort: true keeps the -resume cache, otherwise the new mtime re-runs MultiQC
    // GWAS name only here, in meta_magma it would change every task hash
    ch_magma_manifest = ch_raw_input
        .map { row -> row.meta_magma + [ gwas: row.gwas_name ] }
        .unique()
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

    NORMALIZE(ch_normalize_params, bim_file)
    ch_versions = ch_versions.mix(NORMALIZE.out.versions.first())

    ch_positional_mapping_params.branch { meta ->
        skip: meta.id.startsWith("SKIP")
        run:  true
    }.set { pos_branches }

    ch_pos_active = POSITIONAL_MAPPING(pos_branches.run, bim_file, gtf_file).positional_mapping_output
    ch_versions   = ch_versions.mix(POSITIONAL_MAPPING.out.versions.first())
    ch_pos_skip   = pos_branches.skip.map { meta -> tuple(meta, []) }
    ch_pos_res    = ch_pos_active.mix(ch_pos_skip)

    ch_eqtl_mapping_params.branch { row ->
        skip: row[0].id.startsWith("SKIP")
        run:  true
    }.set { eqtl_branches }

    // GTEx v8 is hg38, the lookup table maps it to hg19
    def gtex_lookup = params.gtex_lookup_table ? file(params.gtex_lookup_table, checkIfExists: true) : []
    ch_eqtl_active = EQTL_MAPPING(eqtl_branches.run, bim_file, gtex_lookup).eqtl_mapping_output
    ch_versions    = ch_versions.mix(EQTL_MAPPING.out.versions.first())
    ch_eqtl_skip   = eqtl_branches.skip.map { meta, _f -> tuple(meta, []) }
    ch_eqtl_res    = ch_eqtl_active.mix(ch_eqtl_skip)

    ch_hic_mapping_params.branch { row ->
        skip: row[0].id.startsWith("SKIP")
        run:  true
    }.set { hic_branches }

    ch_hic_active = HIC_MAPPING(hic_branches.run, bim_file, gtf_file).hic_mapping_output
    ch_versions   = ch_versions.mix(HIC_MAPPING.out.versions.first())
    ch_hic_skip   = hic_branches.skip.map { meta, _f -> tuple(meta, []) }
    ch_hic_res    = ch_hic_active.mix(ch_hic_skip)

    // TOM: one network per expression matrix, one propagation per TOM x eQTL
    ch_tom_params.branch { row ->
        skip:  row[0].id.startsWith("SKIP")
        given: row[0].given     // tom_pairs_file
        run:   true
    }.set { tom_branches }

    ch_tom_pairs = CALCULATE_TOM(tom_branches.run).tom_pairs.mix(tom_branches.given)
    ch_versions  = ch_versions.mix(CALCULATE_TOM.out.versions.first())

    ch_tom_map_input = ch_tom_map_params
        .filter { meta -> meta.id != "SKIP_TOM" }
        .map { m -> [ m.tom_id, m ] }
        .combine( ch_tom_pairs.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs -> [ m.eqtl_id, m, pairs ] }
        .combine( ch_eqtl_res.map { meta, f -> [ meta.id, f ] }, by: 0 )
        .map { _id, m, pairs, eqtl -> [ m, pairs, eqtl ] }

    ch_tom_active = TOM_MAPPING(ch_tom_map_input).tom_mapping_output
    ch_versions   = ch_versions.mix(TOM_MAPPING.out.versions.first())
    ch_tom_skip   = ch_tom_map_params.filter { meta -> meta.id == "SKIP_TOM" }.map { meta -> tuple(meta, []) }
    ch_tom_res    = ch_tom_active.mix(ch_tom_skip)

    // =========================================================================
    // 3. MERGE
    // =========================================================================

    ch_merge_input = ch_merge_params
        .map { m -> [ m.pos_id, m ] }
        .combine( ch_pos_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p -> [ m.eqtl_id, m, p ] }
        .combine( ch_eqtl_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p, e -> [ m.hic_id, m, p, e ] }
        .combine( ch_hic_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p, e, h -> [ m.tommap_id, m, p, e, h ] }
        .combine( ch_tom_res.map { m, f -> [ m.id, f ] }, by: 0 )
        .map { _id, m, p, e, h, t -> [ m, p, e, h, t ] }

    MERGE(ch_merge_input)
    ch_versions = ch_versions.mix(MERGE.out.versions.first())

    // =========================================================================
    // 4. GENE SCORING
    // =========================================================================

    // fastBAT and mBAT are parts of mBAT-combo, all three come from MBAT_COMBO
    def run_mbat_task = params.run_mbat_combo || params.run_fastbat || params.run_mbat
    if (!params.run_magma && !params.baseline_methods && !params.run_pascalx && !run_mbat_task) {
        error "FATAL: At least one gene-scoring method must be enabled. Set --run_magma, --baseline_methods, " +
              "--run_pascalx, --run_mbat_combo, --run_mbat or --run_fastbat."
    }
    if (params.run_pascalx && !(params.pascalx_mode in ['native', 'mapping'])) {
        error "FATAL: --pascalx_mode must be 'native' (PascalX's own positional window) or " +
              "'mapping' (score the pipeline's merged .annot); got '${params.pascalx_mode}'."
    }

    // One PLINK panel for MAGMA, PascalX and mBAT, checked once
    def needs_bfile = params.run_magma || run_mbat_task || (params.run_pascalx && !params.pascalx_refpanel_dir)
    def bfile_trio  = needs_bfile ? bfileTrio(params.bfile_dir) : []

    ch_scoring_input = ch_magma_params
        .map { m -> [ m.gwas_key, m ] }
        .combine( NORMALIZE.out.norm_output.map { m, f -> [ m.phenocode, f ] }, by: 0 )
        .map { _id, m, gwas -> [ m.mapping_id, m, gwas ] }
        .combine( MERGE.out.final_mapping_output.map { m, f -> [ m.mapping_id, f ] }, by: 0 )
        .map { _id, m, gwas, annot -> [ m, gwas, annot ] }

    ch_gene_scores = channel.empty()

    if (params.run_magma) {
        MAGMA(ch_scoring_input, bfile_trio)
        ch_versions   = ch_versions.mix(MAGMA.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MAGMA.out.genes_out)
    }

    // Baselines: one task and one tool ("baseline-<method>") per method
    if (params.baseline_methods) {
        def baseline_methods = parseBaselineMethods(params.baseline_methods)
        log.info "Baseline gene-scoring methods: ${baseline_methods.join(', ')}"

        ch_baseline_input = ch_scoring_input
            .combine( channel.fromList(baseline_methods) )
            .map { meta, pval, annot, method ->
                [ meta + [ id: meta.id.replace('magma_', "baseline-${method}_"), method: method ], pval, annot ]
            }
        MEAN_SNP_PVALUE(ch_baseline_input)
        ch_versions    = ch_versions.mix(MEAN_SNP_PVALUE.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MEAN_SNP_PVALUE.out.genes_out)
    }

    // Raw GWAS per key, mBAT-combo needs the effect sizes
    ch_trait_raw = ch_raw_input
        .flatMap { row -> [ row.gwas_keys, row.gwas_files ].transpose() }
        .unique()

    if (params.run_pascalx || run_mbat_task || !params.skip_streamlit_report) {
        PREPARE_GENE_ANNOTATION(gtf_file)
        ch_versions        = ch_versions.mix(PREPARE_GENE_ANNOTATION.out.versions)
        // Value channel, so it reaches every scoring task
        ch_gene_annotation = PREPARE_GENE_ANNOTATION.out.annotation.first()
    }

    if (params.run_pascalx) {
        BUILD_PASCALX(file("${projectDir}/assets/pascalx-79ecec6.tar.gz", checkIfExists: true))
        ch_pascalx_runtime = BUILD_PASCALX.out.runtime.first()
        if (params.pascalx_refpanel_dir) {
            ch_pascalx_panel = channel.fromPath(params.pascalx_refpanel_dir, type: 'dir', checkIfExists: true).first()
        }
        else {
            BUILD_PASCALX_REFPANEL(bfile_trio, ch_pascalx_runtime)
            ch_versions      = ch_versions.mix(BUILD_PASCALX_REFPANEL.out.versions)
            ch_pascalx_panel = BUILD_PASCALX_REFPANEL.out.refpanel.first()
        }

        if (params.pascalx_mode == 'mapping') {
            // Score the merged .annot, like MAGMA
            ch_pascalx_input = ch_scoring_input.map { meta, pval, annot ->
                [ meta + [ id: meta.id.replace('magma_', 'pascalx_') ], pval, annot ]
            }
        } else {
            // Window-only rows with PascalX's own window (size from pos_window_up)
            ch_pascalx_input = ch_scoring_input
                .filter { meta, _pval, _annot ->
                    meta.eqtl_id == "SKIP_EQTL" && meta.hic_id == "SKIP_HIC"
                }
                .map { meta, pval, annot ->
                    def w = meta.pos_up ?: '0'
                    [ meta + [ id: meta.id.replace('magma_', 'pascalx_'), window: w ], pval, annot ]
                }
        }

        // SNP chromosomes for the trans-SNP count; the panel's .bim when there is one
        def pascalx_bim = bfile_trio ? bfile_trio.find { f -> f.name.endsWith('.bim') } : bim_file
        PASCALX(ch_pascalx_input, ch_pascalx_panel, ch_gene_annotation, ch_pascalx_runtime, pascalx_bim)
        ch_versions    = ch_versions.mix(PASCALX.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(PASCALX.out.genes_out)
    }

    // PREPARE_MA per GWAS x sample size, then one MBAT_COMBO task per GWAS x mapping
    // gives all three p-values; MBAT_TO_GENESOUT writes each reported one as .genes.out
    // The MBAT_COMBO id stays mbat_<hash> whichever is reported, so -resume reuses it
    if (run_mbat_task) {
        def ch_mbat_bfiles = bfile_trio
        def ch_mbat_bim    = bfile_trio.find { f -> f.name.endsWith('.bim') }

        ch_ma_input = ch_magma_params
            .map { m -> [ m.gwas_key, [ id: maId(m), num_samples: m.num_samples ] ] }
            .unique()
            .combine( ch_trait_raw, by: 0 )
            .map { _key, mm, raw -> [ mm, raw ] }
        PREPARE_MA(ch_ma_input, ch_mbat_bim)
        ch_versions = ch_versions.mix(PREPARE_MA.out.versions.first())

        ch_mbat_input = ch_magma_params
            .map { m -> [ maId(m), m ] }
            .combine( PREPARE_MA.out.ma.map { mm, ma -> [ mm.id, ma ] }, by: 0 )
            .map { _id, m, ma -> [ m.mapping_id, m, ma ] }
            .combine( MERGE.out.final_mapping_output.map { mm, f -> [ mm.mapping_id, f ] }, by: 0 )
            .map { _id, m, ma, annot -> [ m + [ id: m.id.replace('magma_', 'mbat_') ], ma, annot ] }

        MBAT_COMBO(ch_mbat_input, ch_mbat_bfiles, ch_gene_annotation)
        ch_versions = ch_versions.mix(MBAT_COMBO.out.versions.first())

        // [ tool prefix, p-value column of the .gene.assoc.mbat ]
        def mbat_tools = []
        if (params.run_mbat_combo) { mbat_tools << [ 'mbat',      'P_mBATcombo' ] }
        if (params.run_fastbat)    { mbat_tools << [ 'fastbat',   'P_fastBAT' ] }
        if (params.run_mbat)       { mbat_tools << [ 'mbat-only', 'P_mBAT' ] }
        ch_genesout_input = MBAT_COMBO.out.assoc
            .combine( channel.fromList(mbat_tools) )
            .map { m, assoc, tool, pcol ->
                [ m + [ id: m.id.replace('mbat_', "${tool}_"), p_column: pcol ], assoc ]
            }
        MBAT_TO_GENESOUT(ch_genesout_input, ch_gene_annotation)
        ch_versions    = ch_versions.mix(MBAT_TO_GENESOUT.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MBAT_TO_GENESOUT.out.genes_out)
    }

    // Meta-analysis per method over the per-GWAS results, in row order
    // Parts that exist only for the meta-analysis stay out of the reports
    ch_meta_input = ch_meta_requests
        .flatMap { req -> req.parts.withIndex().collect { h, i -> [ h, req, i ] } }
        .combine( ch_gene_scores.map { m, f -> [ idHash(m.id), idTool(m.id), f ] }, by: 0 )
        .map { _h, req, i, tool, f -> [ groupKey("${tool}_${req.hash}".toString(), req.parts.size()), req, tool, i, f ] }
        .groupTuple()
        .map { _key, reqs, tools, idxs, files ->
            // Exactly one result per part, else the meta-analysis would mix studies
            if (idxs.sort(false) != (0..<reqs[0].parts.size()).toList()) {
                error "FATAL: meta-analysis ${tools[0]}_${reqs[0].hash} got parts ${idxs.sort(false)}, " +
                      "expected each of 0..${reqs[0].parts.size() - 1} once."
            }
            def ordered = [ idxs, files ].transpose().sort { a -> a[0] }.collect { a -> a[1] }
            [ reqs[0].meta + [ id: "${tools[0]}_${reqs[0].hash}".toString() ], ordered ]
        }
    GENE_META(ch_meta_input)
    ch_versions    = ch_versions.mix(GENE_META.out.versions.first())
    ch_gene_scores = ch_gene_scores
        .filter { m, _f -> !m.meta_part }
        .mix(GENE_META.out.genes_out)

    // Data bundle for the Streamlit report (report_app/)
    if (!params.skip_streamlit_report) {
        def report_tissue_map = params.report_tissue_map
            ? file(params.report_tissue_map, checkIfExists: true)
            : file("${projectDir}/assets/report_tissue_map.yml", checkIfExists: true)
        def ch_source_pkls = channel.value([])
        def ch_hic_regions = channel.value([])
        if (params.report_snp_lists) {
            ch_source_pkls = ch_pos_active.mix(ch_eqtl_active, ch_hic_active, ch_tom_active)
                .map { _meta, f -> f }
                .collect(sort: true)
                .ifEmpty([])
            HIC_REGIONS(hic_branches.run, gtf_file)
            ch_versions    = ch_versions.mix(HIC_REGIONS.out.versions.first())
            ch_hic_regions = HIC_REGIONS.out.regions.map { _meta, f -> f }.collect(sort: true).ifEmpty([])
        }
        // Samplesheet row per analysis for the report order. Own file, so the MultiQC inputs stay the same
        def ch_report_order = ch_parsed_rows.toList()
            .map { rows ->
                (["analysis_id,sheet_row"] + rows.withIndex().collect { r, i -> "${r.meta_magma.id},${i + 1}".toString() })
                    .join('\n')
            }
            .collectFile(name: 'report_order.csv', newLine: true, sort: true)
        BUILD_REPORT_DATA(
            ch_gene_scores.map { _meta, f -> f }.collect(sort: true),
            MERGE.out.final_mapping_output.map { _meta, f -> f }.collect(sort: true),
            ch_magma_manifest,
            ch_merge_manifest,
            ch_gene_annotation,
            PREPARE_GENE_ANNOTATION.out.gene_types,
            PREPARE_GENE_ANNOTATION.out.gene_exons,
            NORMALIZE.out.norm_output.map { _meta, f -> f }.collect(sort: true),
            ch_source_pkls,
            ch_hic_regions,
            report_tissue_map,
            ch_report_order
        )
        ch_versions = ch_versions.mix(BUILD_REPORT_DATA.out.versions)
    }

    // =========================================================================
    // 5. MULTIQC DATA, per trait: mapping overview, by_tool, by_mapping
    // =========================================================================

    // Tool = leading token of "<tool>_<hash>"
    ch_scores_labeled = ch_gene_scores.map { meta, genes_out ->
        def tool = meta.id.tokenize('_')[0]
        tuple(meta + [ tool: tool ], genes_out)
    }

    // File lists are sorted by name so the task hash is stable for -resume

    // --- by_tool: one tool, its mappings compared (needs >= 2) ---
    ch_by_tool_groups = ch_scores_labeled
        .map { meta, f -> tuple("${meta.trait_id}::${meta.tool}", meta, f) }
        .groupTuple()
        .map { _key, metas, files ->
            def m   = metas[0]
            def lbl = toolLabel(m.tool)
            tuple([ id:           safeName("${m.trait_id}__tool-${m.tool}"),
                    report_type:  'by_tool',
                    trait:        m.trait_id,
                    group_label:  lbl,
                    report_title: "${prettyTrait(m.trait_id)} — ${lbl} (mapping comparison)" ],
                  files.sort(false) { f -> f.name })
        }
        .filter { _meta, files -> files.size() >= 2 }

    // --- by_mapping: one mapping, its tools compared (needs >= 2) ---
    ch_by_mapping_groups = ch_scores_labeled
        .map { meta, f -> tuple("${meta.trait_id}::${meta.mapping_id}", meta, f) }
        .groupTuple()
        .map { _key, metas, files ->
            def m    = metas[0]
            def lbl  = mappingLabel(m)
            // Hash in the id, so mappings with the same label don't collide
            def hash = m.mapping_id.toString().replaceFirst(/^merge_/, '')
            tuple([ id:           safeName("${m.trait_id}__map-${lbl}-${hash}"),
                    report_type:  'by_mapping',
                    trait:        m.trait_id,
                    group_label:  lbl,
                    report_title: "${prettyTrait(m.trait_id)} — ${lbl} (tool comparison)" ],
                  files.sort(false) { f -> f.name })
        }
        .filter { _meta, files -> files.size() >= 2 }

    GENERATE_GENE_SCORE_MULTIQC(ch_by_tool_groups.mix(ch_by_mapping_groups), ch_magma_manifest.collect())
    ch_versions = ch_versions.mix(GENERATE_GENE_SCORE_MULTIQC.out.versions.first())

    // --- mapping overview ---
    ch_mapping_overview_groups = ch_result_params
        .map { m -> tuple(m.mapping_id, m.trait_id) }
        .unique()
        .combine( MERGE.out.final_mapping_output.map { mm, annot -> tuple(mm.mapping_id, annot) }, by: 0 )
        .map { _mid, trait_id, annot -> tuple(trait_id, annot) }
        .groupTuple()
        .map { trait_id, annots ->
            tuple([ id:           safeName("${trait_id}__mapping-overview"),
                    trait:        trait_id,
                    report_title: "${prettyTrait(trait_id)} — mapping overview" ],
                  annots.sort(false) { a -> a.name })
        }

    GENERATE_MAPPING_MULTIQC(ch_mapping_overview_groups, ch_magma_manifest.collect())
    ch_versions = ch_versions.mix(GENERATE_MAPPING_MULTIQC.out.versions.first())

    // =========================================================================
    // 6. MULTIQC REPORTS, one HTML per group
    // =========================================================================

    // Shared by every report
    def ch_collated_versions = softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:     'nf_core_gwasgeneassociationtesting_software_mqc_versions.yml',
            sort:     true,
            newLine:  true
        )

    def ch_summary_params   = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))

    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

    def ch_shared_mqc_files = channel.empty()
        .mix(ch_collated_versions)
        .mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        .mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
        .collect()

    def ch_mqc_config = multiqc_config
        ? file(multiqc_config, checkIfExists: true)
        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)
    def ch_mqc_logo = multiqc_logo ? file(multiqc_logo, checkIfExists: true) : []

    // combine() flattens the shared files: items = [ meta, report_dir, shared_1, ... ]
    ch_multiqc_inputs = GENERATE_GENE_SCORE_MULTIQC.out.report_dir
        .mix(GENERATE_MAPPING_MULTIQC.out.report_dir)
        .combine(ch_shared_mqc_files)
        .map { items ->
            def meta  = items[0]
            def files = items[1..-1]
            [ meta, files, ch_mqc_config, ch_mqc_logo, [], [] ]
        }

    MULTIQC(ch_multiqc_inputs)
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

// Samplesheet list cell -> list of strings: "[a,b]", "a;b", "a,b" or a single "a"
def parseList(value) {
    def s = value?.toString()?.trim() ?: ''
    if (s.startsWith('[') && s.endsWith(']')) {
        s = s.substring(1, s.length() - 1)
    }
    return s.split(/[,;]/).collect { v -> v.trim() }.findAll { v -> v }
}

// GWAS file name without its data extensions, e.g. "clozuk_pgc2.meta.sumstats"
def gwasBaseName(f) {
    return f.name.replaceAll(/(\.(txt|tsv|csv|tbl))?(\.gz)?$/, '')
}

// Absolute path of a file, the identity of an input file in every id
def canonicalPath(f) {
    return f.toUriString()
}

// Signature of a step: every setting by name, empty ones explicit, so that no two
// different settings give the same string (docs/usage.md#analysis-ids)
def sigOf(Map fields) {
    return fields.collect { k, v ->
        def val = v == null ? '' : v.toString().trim()
        "${k}=${val == '' ? '<none>' : val}"
    }.join('|').toString()
}

// "<prefix>_<first 12 hex digits of md5(signature)>"; checkSamplesheet() stops on a collision
def sigId(prefix, sig) {
    return "${prefix}_${sig.toString().md5().substring(0, 12)}".toString()
}

// Stable key of a GWAS file: name plus hash of its full path
def gwasKey(f) {
    return "${safeName(gwasBaseName(f))}_${canonicalPath(f).md5().substring(0, 12)}".toString()
}

// "<tool>_<hash>" ids, the tool never contains '_'
// One .ma per GWAS file and sample size, shared by all mappings of that GWAS
def maSig(m) { return sigOf(gwas: m.gwas_key, n: m.num_samples) }
def maId(m) { return sigId('ma', maSig(m)) }
def idTool(id) { return id.toString().substring(0, id.toString().indexOf('_')) }
def idHash(id) { return id.toString().substring(id.toString().indexOf('_') + 1) }

// The one complete .bed/.bim/.fam trio in dir; several panels or a lone file stop the run,
// since each tool would otherwise pick "the first" file on its own
def bfileTrio(dir) {
    if (!dir) {
        error "FATAL: --bfile_dir (PLINK reference panel) is required for MAGMA, PascalX and mBAT."
    }
    def panel_files = ["bed", "bim", "fam"].collectMany { ext -> files("${dir}/*.${ext}") }
    def by_prefix = panel_files.groupBy { f -> f.baseName }
    def complete  = by_prefix.findAll { _p, fs -> fs.collect { f -> f.extension }.toSet() == ['bed', 'bim', 'fam'].toSet() }
    if (by_prefix.size() != 1 || complete.size() != 1) {
        error "FATAL: --bfile_dir ${dir} must hold exactly one PLINK panel (<prefix>.bed/.bim/.fam); " +
              "found: ${panel_files.collect { f -> f.name }.sort() ?: 'none'}. Move the other files elsewhere."
    }
    return complete.values().first().sort { f -> f.name }
}

// Settings without their mapping are ignored; say so instead of dropping them silently
def warnOrphans(row, pheno, cols, needs) {
    def set_cols = cols.findAll { c -> row[c]?.toString()?.trim() }
    if (set_cols) {
        log.warn "Row '${pheno}': ${set_cols.join(', ')} set without ${needs}; ignored."
    }
}

// GWAS file paths of a parsed row
def gwasPaths(r) { return r.gwas_files.collect { f -> f.toString() } }

// Cross-row checks on the rows from linkMetaParts(); per-row checks happen while parsing
def checkSamplesheet(rows) {
    def problems = []

    // One id, one set of settings. Ids are 12-digit hashes, so a clash is a hash collision
    def sigs = rows.collectMany { r ->
        r.sigs + r.scoring_units.collect { u -> [ maId(u), maSig(u) ] } +
            r.scoring_units.findAll { u -> u.meta_part }.collect { u -> [ u.id, u.part_sig ] }
    }
    sigs.groupBy { e -> e[0] }.each { id, entries ->
        def variants = entries.collect { e -> e[1] }.unique()
        if (variants.size() > 1) {
            problems << "id ${id} stands for different settings (hash collision): ${variants.join(' / ')}. " +
                        "Please report this; renaming one of the files avoids it."
        }
    }
    // Same trait, sample sizes and mapping must be the same GWAS: reports and MultiQC key
    // results by trait, tool and mapping
    rows.groupBy { r -> "${r.pheno}|${r.ns}|${r.meta_magma.mapping_id}".toString() }.each { _k, group ->
        def variants = group.collect { r -> "'${r.gwas_name}' = ${gwasPaths(r).collect { f -> f.tokenize('/')[-1] }}" }.unique()
        if (variants.size() > 1) {
            problems << "Rows '${group[0].pheno}' with the same sample sizes ${group[0].ns} and mapping " +
                        "describe different GWAS: ${variants.join('; ')}. Check gwas_file and num_samples of these rows."
        }
    }
    // One file set, one label
    rows.groupBy { r -> gwasPaths(r) }.each { fs, group ->
        def labels = group.collect { r -> r.gwas_name }.unique()
        if (labels.size() > 1) {
            problems << "The GWAS file(s) ${fs.collect { f -> f.tokenize('/')[-1] }} carry several gwas_label values: " +
                        "${labels.join(', ')}."
        }
    }
    // One label, one file set
    rows.groupBy { r -> r.gwas_name }.each { label, group ->
        def sets = group.collect { r -> gwasPaths(r) }.unique()
        if (sets.size() > 1) {
            problems << "gwas_label '${label}' is used for different GWAS file sets: " +
                        "${sets.collect { s -> s.collect { f -> f.tokenize('/')[-1] } }.join('; ')}."
        }
    }
    if (problems) {
        error "FATAL: the samplesheet is inconsistent:\n  - " + problems.unique().join('\n  - ')
    }

    // Duplicate rows only warn
    def dups = rows.countBy { r -> "${r.meta_magma.id}|${r.gwas_name}".toString() }.findAll { _k, n -> n > 1 }
    if (dups) {
        def names = rows.findAll { r -> dups.containsKey("${r.meta_magma.id}|${r.gwas_name}".toString()) }
            .collect { r -> "${r.pheno} (${r.gwas_name})" }.unique()
        log.warn "Samplesheet rows listed more than once (run once): ${names.join(', ')}"
    }
}

// Multi-GWAS rows score each GWAS as a part; a part equal to a single-GWAS row reuses its run.
// A part's id depends only on GWAS file, sample size and mapping, so meta rows that share a
// study share its part, and parts of different studies never share an id
def linkMetaParts(rows) {
    def singles = [:]
    rows.findAll { r -> !r.is_meta }.each { r ->
        singles["${r.gwas_keys[0]}|${r.ns[0]}|${r.meta_magma.mapping_id}".toString()] = r.meta_magma
    }
    def generated = [:]     // part id -> part, the first row's copy is used by all
    return rows.collect { r ->
        if (!r.is_meta) {
            return r + [ scoring_units: [ r.meta_magma ], meta_request: null ]
        }
        def units = []
        def parts = []
        r.gwas_keys.eachWithIndex { key, i ->
            def n      = r.ns[i]
            def mid    = r.meta_magma.mapping_id
            def shared = singles["${key}|${n}|${mid}".toString()]
            def part   = shared
            if (!shared) {
                def psig = sigOf(part: 'meta', gwas: canonicalPath(r.gwas_files[i]), n: n, mapping: mid)
                def pid  = sigId('magma', psig)
                part = generated[pid] ?: r.meta_magma + [
                    id:          pid,
                    trait_id:    "${r.pheno}__part${i + 1}".toString(),
                    num_samples: n,
                    gwas_key:    key,
                    meta_part:   true,
                    part_sig:    psig ]
                generated[pid] = part
                units << part
            }
            parts << idHash(part.id)
        }
        return r + [ scoring_units: units,
                     meta_request:  [ hash: idHash(r.meta_magma.id), meta: r.meta_magma, parts: parts ] ]
    }
}

// MAGMA manifest CSV with only the columns that have a value in some row
def buildMagmaManifest(rows) {
    def headers = ["id", "trait_id", "gwas", "gwas_key", "num_samples", "mapping_id",
                   "pos_up", "pos_down",
                   "eqtl_tissue", "eqtl_pval", "eqtl_tss",
                   "hic_file", "hic_dist", "hic_score", "hic_up", "hic_down", "hic_res", "hic_anchor",
                   "tom_expr", "tom_threshold", "tom_beta"]
    def active = headers.findAll { h -> rows.any { r -> isValidManifestValue(r[h]) } }
    // Sorted, so the content is stable across runs and -resume keeps it
    def lines  = [active.join(',')] + rows.collect { r ->
        active.collect { h -> isValidManifestValue(r[h]) ? r[h] : '' }.join(',')
    }.sort()
    return lines.join('\n')
}

def isValidManifestValue(v) {
    v != null && v.toString().trim() != '' && v != 'NONE' && !v.toString().startsWith('SKIP_')
}

// "atrial_fibrillation" -> "Atrial Fibrillation"
def prettyTrait(trait) {
    if (!trait) return 'Unknown'
    return trait.toString().split('_').collect { w -> w ? w.capitalize() : w }.join(' ')
}

// Same as METHODS in bin/mean_snp_pvalue.py
def baselineMethodLabels() {
    return [ meanchi2: 'Baseline mean-chi2',
             fisher:   'Baseline Fisher',
             minp:     'Baseline min-p (Sidak)',
             meanp:    'Baseline mean-p' ]
}

// params.baseline_methods (list or comma string) -> validated list
def parseBaselineMethods(value) {
    def valid   = baselineMethodLabels().keySet()
    def methods = (value instanceof List ? value : value.toString().split(','))
        .collect { v -> v.toString().trim() }.findAll { v -> v }.unique()
    if (!methods) {
        error "FATAL: --baseline_methods is empty. Choose one or more of: ${valid.join(', ')}."
    }
    def unknown = methods.findAll { mth -> !valid.contains(mth) }
    if (unknown) {
        error "FATAL: unknown --baseline_methods value(s): ${unknown.join(', ')}. " +
              "Valid methods are: ${valid.join(', ')}."
    }
    return methods
}

// Display label of a tool prefix
def toolLabel(tool) {
    def labels = [ magma: 'MAGMA', baseline: 'Mean-SNP-p baseline', pascalx: 'PascalX', mbat: 'mBAT-combo',
                   fastbat: 'fastBAT', 'mbat-only': 'mBAT' ]
    def name = tool?.toString() ?: ''
    if (name.startsWith('baseline-')) {
        def method = name.substring('baseline-'.length())
        return baselineMethodLabels().getOrDefault(method, "Baseline ${method}")
    }
    return labels.getOrDefault(tool, tool)
}

// Mapping label like in bin/utils.py, e.g. "U10D10+HiC-adultbrain"
def mappingLabel(m) {
    def parts = []
    if (isValidManifestValue(m.pos_up) && isValidManifestValue(m.pos_down)) {
        parts << "U${(m.pos_up as int).intdiv(1000)}D${(m.pos_down as int).intdiv(1000)}"
    }
    if (isValidManifestValue(m.eqtl_tissue)) {
        parts << "EQTL-${m.eqtl_tissue}"
    }
    if (isValidManifestValue(m.hic_file)) {
        parts << "HiC-${m.hic_file.toString().replace('_hic', '').replace('hic_', '')}"
    }
    if (isValidManifestValue(m.tom_expr)) {
        parts << "TOM-${m.tom_expr}"
    }
    return parts ? parts.join('+') : 'unmapped'
}

// Safe for ids and file names
def safeName(s) {
    return s.toString().replaceAll('[^0-9A-Za-z._+-]', '_')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
