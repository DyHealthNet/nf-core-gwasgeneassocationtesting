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
include { MBAT_COMBO                  } from '../modules/local/mbat_combo/main'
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
    outdir

    main:

    ch_versions = channel.empty()

    // =========================================================================
    // 1. PARSE SAMPLESHEET
    //    Parse each CSV row into typed meta objects with MD5-based IDs for
    //    deduplication across mapping strategies.
    //
    //    A row may list several GWAS files ("[a.gz,b.gz]" or "a.gz;b.gz", with
    //    one num_samples per file): each GWAS is scored on its own and the row's
    //    result is their meta-analysis (GENE_META, as `magma --meta`).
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
        def num_samples = is_meta ? ns.collect { n -> n as long }.sum().toString() : ns[0]
        // Name of the GWAS itself (rows of one GWAS share it across mappings), for the report.
        def gwas_name = row.gwas_label?.toString()?.trim() ?:
            gwas_files.collect { f -> gwasBaseName(f) }.join('+')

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
            if (h_anchor == "promoter") h_anchor = ""
            def hic_sig = [hic_file.baseName, h_dist, h_score, h_up, h_down, h_res, h_anchor].findAll { it }.join('_')
            hic_id = "hic_${hic_sig.md5().substring(0, 6)}"
        }

        // --- TOM (nMAGMA co-expression network) ---
        // The network step propagates eQTL SNPs across strongly co-expressed
        // gene pairs, so it is only meaningful alongside an eQTL mapping.
        // The network comes either from an expression matrix (CALCULATE_TOM builds it) or
        // as a ready-made gene-pair list (tom_pairs_file, e.g. nMAGMA's published pairs).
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
            // A given pair list is used as is; threshold and beta only apply to CALCULATE_TOM.
            tom_thresh = tom_given ? "" : (row.tom_threshold?.toString()?.trim() ?: params.tom_threshold.toString())
            tom_beta   = tom_given ? "" : (row.tom_beta?.toString()?.trim() ?: "")
            // The TOM itself depends only on the expression matrix and its own
            // parameters, so it is deduplicated separately from the (TOM x eQTL)
            // propagation that actually produces the annotation.
            def tom_sig = [tom_given ? 'pairs' : '', tom_base, tom_thresh, tom_beta].findAll { it }.join('_')
            tom_id      = "tom_${tom_sig.md5().substring(0, 6)}"
            tommap_id   = "tommap_${"${tom_id}_${eqtl_id}".md5().substring(0, 6)}"
        }

        // The TOM id is only appended when the network step is actually active, so
        // mapping ids of existing pos/eQTL/Hi-C runs stay stable (and -resume keeps working).
        def mapping_sig = "${pos_id}_${eqtl_id}_${hic_id}" + (tommap_id != "SKIP_TOM" ? "_${tommap_id}" : "")
        def mapping_id  = "merge_${mapping_sig.md5().substring(0, 6)}"
        def magma_sig   = "${pheno}_${ns.join('+')}_${mapping_id}"
        def magma_id    = "magma_${magma_sig.md5().substring(0, 6)}"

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
            eqtl_file: eqtl_file,
            hic_file:  hic_file,
            tom_file:  tom_file
        ]
    }

    // Scoring units: every single-GWAS row, plus the per-GWAS parts of each
    // multi-GWAS row that no single-GWAS row already scores (see linkMetaParts).
    ch_raw_input = ch_parsed_rows.toList().flatMap { rows -> linkMetaParts(rows) }

    // One normalisation per GWAS file, however many rows use it.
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
    // Results the reports show: single-GWAS rows and the meta-analysis of multi-GWAS rows.
    ch_result_params             = ch_raw_input.map { row -> row.meta_magma }.unique()
    ch_meta_requests             = ch_raw_input.map { row -> row.meta_request }.filter { req -> req }.unique()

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
        .map { meta, f -> "${meta.id},${meta.hic},${meta.dist},${meta.score},${meta.up},${meta.down},${meta.res},${meta.anchor ?: 'promoter'},${f.name}" }
        .collectFile(name: 'hic_mapping_manifest.csv', storeDir: "${params.outdir}/hic",
                     newLine: true, sort: true,
                     seed: "id,hic_file,hic_max_interaction_distance,min_hic_score,hic_promoter_upstream,hic_promoter_downstream,hic_resolution,hic_anchor,original_hic_file")

    ch_tom_params
        .filter { meta, f -> meta.id != "SKIP_TOM" }
        .map { meta, f -> "${meta.id},${meta.expr},${meta.threshold},${meta.beta},${f.name}" }
        .collectFile(name: 'tom_manifest.csv', storeDir: "${params.outdir}/tom",
                     newLine: true, sort: true, seed: "id,expression_matrix,tom_threshold,tom_beta,original_expression_file")

    ch_merge_manifest = ch_merge_params
        .map { meta -> "${meta.mapping_id},${meta.pos_id},${meta.eqtl_id},${meta.hic_id},${meta.tommap_id}" }
        .collectFile(name: 'merged_mappings_manifest.csv', storeDir: "${params.outdir}/merge",
                     newLine: true, sort: true,
                     seed: "mapping_id,positional_mapping_id,eqtl_mapping_id,hic_mapping_id,tom_mapping_id")

    // A single, pre-sorted CSV string, so sort: true leaves the content as is —
    // but with sort: false collectFile skips its -resume cache and rewrites the
    // file every run, and the new mtime re-runs every MultiQC task consuming it.
    // The GWAS name goes into the manifest only: adding it to meta_magma would change
    // every scoring task's hash and invalidate their -resume caches.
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

    // GTEx v8 eQTLs are hg38 and need the lookup table to reach hg19 (the .bim's build).
    def gtex_lookup = params.gtex_lookup_table ? file(params.gtex_lookup_table, checkIfExists: true) : []
    ch_eqtl_active = EQTL_MAPPING(eqtl_branches.run, bim_file, gtex_lookup).eqtl_mapping_output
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
        skip:  it[0].id.startsWith("SKIP")
        given: it[0].given     // tom_pairs_file: already a gene-pair list
        run:   true
    }.set { tom_branches }

    ch_tom_pairs = CALCULATE_TOM(tom_branches.run).tom_pairs.mix(tom_branches.given)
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

    if (!params.run_magma && !params.baseline_methods && !params.run_pascalx && !params.run_mbat_combo) {
        error "FATAL: At least one gene-scoring method must be enabled. Set --run_magma, --baseline_methods, --run_pascalx or --run_mbat_combo."
    }
    if (params.run_pascalx && !(params.pascalx_mode in ['native', 'mapping'])) {
        error "FATAL: --pascalx_mode must be 'native' (PascalX's own positional window) or " +
              "'mapping' (score the pipeline's merged .annot); got '${params.pascalx_mode}'."
    }

    ch_scoring_input = ch_magma_params
        .map { m -> [ m.gwas_key, m ] }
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

    // SNP-p-value aggregation baselines, enabled by listing them in
    // --baseline_methods. Several can run at once; each runs as its own task and
    // is reported as its own tool ("baseline-<method>"), so they can be compared
    // against each other and against MAGMA/PascalX/mBAT in the same report.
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

    // -------------------------------------------------------------------------
    // PascalX and mBAT-combo do their own (window based) SNP-to-gene assignment,
    // so they run once per trait on the GWAS rather than per mapping combination
    // and do not consume the merged .annot file. Both need a gene annotation
    // derived from the GTF.
    // -------------------------------------------------------------------------

    // Raw GWAS file per GWAS key (mBAT-combo needs the effect sizes).
    ch_trait_raw = ch_raw_input
        .flatMap { row -> [ row.gwas_keys, row.gwas_files ].transpose() }
        .unique()

    if (params.run_pascalx || params.run_mbat_combo || !params.skip_streamlit_report) {
        PREPARE_GENE_ANNOTATION(gtf_file)
        ch_versions        = ch_versions.mix(PREPARE_GENE_ANNOTATION.out.versions)
        // .first() turns the single-item queue into a value channel so it
        // broadcasts to every per-trait scoring task.
        ch_gene_annotation = PREPARE_GENE_ANNOTATION.out.annotation.first()
    }

    // PascalX
    if (params.run_pascalx) {
        BUILD_PASCALX(file("${projectDir}/assets/pascalx-79ecec6.tar.gz", checkIfExists: true))
        ch_pascalx_runtime = BUILD_PASCALX.out.runtime.first()
        if (params.pascalx_refpanel_dir) {
            ch_pascalx_panel = channel.fromPath(params.pascalx_refpanel_dir, type: 'dir', checkIfExists: true).first()
        }
        else {
            ch_pascalx_bfiles = channel.fromPath("${params.bfile_dir}/*.{bed,bim,fam}").collect()
            BUILD_PASCALX_REFPANEL(ch_pascalx_bfiles, ch_pascalx_runtime)
            ch_versions      = ch_versions.mix(BUILD_PASCALX_REFPANEL.out.versions)
            ch_pascalx_panel = BUILD_PASCALX_REFPANEL.out.refpanel.first()
        }

        if (params.pascalx_mode == 'mapping') {
            // Score the pipeline's SNP-to-gene mapping (positional + eQTL + Hi-C + TOM),
            // like MAGMA: one run per (trait x mapping combination).
            ch_pascalx_input = ch_scoring_input.map { meta, pval, annot ->
                [ meta + [ id: meta.id.replace('magma_', 'pascalx_') ], pval, annot ]
            }
        } else {
            // Score only window-only rows (no eQTL, no Hi-C) using PascalX's
            // own window-based SNP-to-gene assignment — no .annot file.
            // The window size is taken directly from the samplesheet's
            // pos_window_up column.
            ch_pascalx_input = ch_scoring_input
                .filter { meta, _pval, _annot ->
                    meta.eqtl_id == "SKIP_EQTL" && meta.hic_id == "SKIP_HIC"
                }
                .map { meta, pval, annot ->
                    def w = meta.pos_up ?: '0'
                    [ meta + [ id: meta.id.replace('magma_', 'pascalx_'), window: w ], pval, annot ]
                }
        }

        PASCALX(ch_pascalx_input, ch_pascalx_panel, ch_gene_annotation, ch_pascalx_runtime)
        ch_versions    = ch_versions.mix(PASCALX.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(PASCALX.out.genes_out)
    }

    // mBAT-combo
    if (params.run_mbat_combo) {
        ch_mbat_bfiles = channel.fromPath("${params.bfile_dir}/*.{bed,bim,fam}").collect()

        // Score the pipeline's .annot mapping (pos+eQTL+Hi-C): one run per
        // (trait x mapping), from the raw GWAS (for effect sizes) + the .annot.
        ch_mbat_input = ch_magma_params
            .map { m -> [ m.gwas_key, m ] }
            .combine( ch_trait_raw, by: 0 )
            .map { _trait, m, raw -> [ m.mapping_id, m, raw ] }
            .combine( MERGE.out.final_mapping_output.map { mm, f -> [ mm.mapping_id, f ] }, by: 0 )
            .map { _id, m, raw, annot -> [ m + [ id: m.id.replace('magma_', 'mbat_') ], raw, annot ] }

        MBAT_COMBO(ch_mbat_input, ch_mbat_bfiles, ch_gene_annotation)
        ch_versions    = ch_versions.mix(MBAT_COMBO.out.versions.first())
        ch_gene_scores = ch_gene_scores.mix(MBAT_COMBO.out.genes_out)
    }

    // Multi-GWAS rows: meta-analyse each method's per-GWAS results (in the row's
    // GWAS order) once all of them exist. Parts that only exist for the meta-
    // analysis are kept out of the reports; parts shared with a single-GWAS row
    // are reported as that row.
    ch_meta_input = ch_meta_requests
        .flatMap { req -> req.parts.withIndex().collect { h, i -> [ h, req, i ] } }
        .combine( ch_gene_scores.map { m, f -> [ idHash(m.id), idTool(m.id), f ] }, by: 0 )
        .map { _h, req, i, tool, f -> [ groupKey("${tool}_${req.hash}".toString(), req.parts.size()), req, tool, i, f ] }
        .groupTuple()
        .map { _key, reqs, tools, idxs, files ->
            def ordered = [ idxs, files ].transpose().sort { a -> a[0] }.collect { a -> a[1] }
            [ reqs[0].meta + [ id: "${tools[0]}_${reqs[0].hash}".toString() ], ordered ]
        }
    GENE_META(ch_meta_input)
    ch_versions    = ch_versions.mix(GENE_META.out.versions.first())
    ch_gene_scores = ch_gene_scores
        .filter { m, _f -> !m.meta_part }
        .mix(GENE_META.out.genes_out)

    // Data bundle for the interactive report (report_app/): every run, every mapping.
    if (!params.skip_streamlit_report) {
        def report_tissue_map = params.report_tissue_map
            ? file(params.report_tissue_map, checkIfExists: true)
            : file("${projectDir}/assets/report_tissue_map.yml", checkIfExists: true)
        def ch_source_pkls = Channel.value([])
        def ch_hic_regions = Channel.value([])
        if (params.report_snp_lists) {
            ch_source_pkls = ch_pos_active.mix(ch_eqtl_active, ch_hic_active, ch_tom_active)
                .map { _meta, f -> f }
                .collect(sort: true)
                .ifEmpty([])
            HIC_REGIONS(hic_branches.run, gtf_file)
            ch_versions    = ch_versions.mix(HIC_REGIONS.out.versions.first())
            ch_hic_regions = HIC_REGIONS.out.regions.map { _meta, f -> f }.collect(sort: true).ifEmpty([])
        }
        // Samplesheet row of every analysis, for the report's "Samplesheet" order. A file of its own: a column
        // in the MAGMA manifest would also change the MultiQC inputs and re-run those tasks.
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
    // 5. MULTIQC DATA GENERATION — one report group per fixed dimension
    //
    //    Every report is scoped to a single trait. Three report families:
    //      * mapping overview : structural comparison of a trait's mappings
    //      * by_tool          : one scoring tool, its mapping strategies compared
    //      * by_mapping       : one mapping strategy, its scoring tools compared
    //    (see conf/modules.config for how each becomes its own HTML)
    // =========================================================================

    // Tag each gene-score result with the tool that produced it. Result files are
    // named "<tool>_<hash>.genes.out", so the tool is the id's leading token.
    ch_scores_labeled = ch_gene_scores.map { meta, genes_out ->
        def tool = meta.id.tokenize('_')[0]
        tuple(meta + [ tool: tool ], genes_out)
    }

    // groupTuple keeps files in arrival order, which varies with task completion
    // order; the file lists below are therefore sorted by name so the MultiQC
    // command line (and thus the task hash) is stable and -resume can cache it.

    // --- by_tool: fix the tool, compare mapping strategies -------------------
    // Only emit a report when there are >= 2 mappings to actually compare.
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

    // --- by_mapping: fix the mapping strategy, compare tools -----------------
    // Only emit a report when there are >= 2 tools to actually compare.
    ch_by_mapping_groups = ch_scores_labeled
        .map { meta, f -> tuple("${meta.trait_id}::${meta.mapping_id}", meta, f) }
        .groupTuple()
        .map { _key, metas, files ->
            def m    = metas[0]
            def lbl  = mappingLabel(m)
            // Append the mapping's short hash so distinct mappings that share a
            // readable label (e.g. same window + Hi-C file, different resolution)
            // never collide on the output filename. Title/label stay clean.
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

    // --- mapping overview: per trait, structural comparison of its mappings --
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
    // 6. MULTIQC REPORTS — one HTML per report group
    // =========================================================================

    // Shared content that every report should carry.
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

    // One MULTIQC invocation per report group: the group's YAML directory plus
    // the shared content. The HTML is named after meta.id (conf/modules.config).
    // combine() spreads the collected shared-file list into separate elements, so
    // a single-param closure with a slice rebuilds the flat per-report file list:
    //   items = [ meta, report_dir, shared_1, shared_2, ... ]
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

// Samplesheet list cell -> list of strings: "[a,b]", "a;b", "a,b" or a single "a".
def parseList(value) {
    def s = value?.toString()?.trim() ?: ''
    if (s.startsWith('[') && s.endsWith(']')) {
        s = s.substring(1, s.length() - 1)
    }
    return s.split(/[,;]/).collect { it.trim() }.findAll { it }
}

// GWAS file name without its data extensions, e.g. "clozuk_pgc2.meta.sumstats".
def gwasBaseName(f) {
    return f.name.replaceAll(/(\.(txt|tsv|csv|tbl))?(\.gz)?$/, '')
}

// Stable key of one GWAS file: readable name plus a hash of its full path.
def gwasKey(f) {
    return "${safeName(gwasBaseName(f))}_${f.toString().md5().substring(0, 6)}".toString()
}

// "<tool>_<hash>" result ids: the tool never contains '_' (baselines use '-').
def idTool(id) { return id.toString().substring(0, id.toString().indexOf('_')) }
def idHash(id) { return id.toString().substring(id.toString().indexOf('_') + 1) }

// Attach what each parsed row has to score. A single-GWAS row scores itself. A
// multi-GWAS row scores each of its GWAS on the row's mapping ("parts") and asks
// GENE_META to combine them; a part identical to a single-GWAS row (same GWAS
// file, sample size and mapping) reuses that row's run instead of repeating it.
def linkMetaParts(rows) {
    def singles = [:]
    rows.findAll { r -> !r.is_meta }.each { r ->
        singles["${r.gwas_keys[0]}|${r.ns[0]}|${r.meta_magma.mapping_id}".toString()] = r.meta_magma
    }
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
            def part   = shared ?: r.meta_magma + [
                id:          "magma_${"${r.pheno}__part${i + 1}_${n}_${mid}".md5().substring(0, 6)}".toString(),
                trait_id:    "${r.pheno}__part${i + 1}".toString(),
                num_samples: n,
                gwas_key:    key,
                meta_part:   true ]
            if (!shared) {
                units << part
            }
            parts << idHash(part.id)
        }
        return r + [ scoring_units: units,
                     meta_request:  [ hash: idHash(r.meta_magma.id), meta: r.meta_magma, parts: parts ] ]
    }
}

// Build the dynamic MAGMA manifest CSV, keeping only columns that have at least
// one non-empty, non-SKIP value across all rows.
def buildMagmaManifest(rows) {
    def headers = ["id", "trait_id", "gwas", "gwas_key", "num_samples", "mapping_id",
                   "pos_up", "pos_down",
                   "eqtl_tissue", "eqtl_pval", "eqtl_tss",
                   "hic_file", "hic_dist", "hic_score", "hic_up", "hic_down", "hic_res", "hic_anchor",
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

// Human-readable trait name, e.g. "atrial_fibrillation" -> "Atrial Fibrillation".
def prettyTrait(trait) {
    if (!trait) return 'Unknown'
    return trait.toString().split('_').collect { it ? it.capitalize() : it }.join(' ')
}

// Valid SNP-p-value aggregation baselines, mirroring METHODS in bin/mean_snp_pvalue.py.
def baselineMethodLabels() {
    return [ meanchi2: 'Baseline mean-chi2',
             fisher:   'Baseline Fisher',
             minp:     'Baseline min-p (Sidak)',
             meanp:    'Baseline mean-p' ]
}

// Normalise params.baseline_methods (a list, or a comma-separated string) into a
// validated list of method names.
def parseBaselineMethods(value) {
    def valid   = baselineMethodLabels().keySet()
    def methods = (value instanceof List ? value : value.toString().split(','))
        .collect { it.toString().trim() }.findAll { it }.unique()
    if (!methods) {
        error "FATAL: --baseline_methods is empty. Choose one or more of: ${valid.join(', ')}."
    }
    def unknown = methods.findAll { !valid.contains(it) }
    if (unknown) {
        error "FATAL: unknown --baseline_methods value(s): ${unknown.join(', ')}. " +
              "Valid methods are: ${valid.join(', ')}."
    }
    return methods
}

// Display label for a gene-scoring tool given its short id (filename prefix).
def toolLabel(tool) {
    def labels = [ magma: 'MAGMA', baseline: 'Mean-SNP-p baseline', pascalx: 'PascalX', mbat: 'mBAT-combo' ]
    def name = tool?.toString() ?: ''
    if (name.startsWith('baseline-')) {
        def method = name.substring('baseline-'.length())
        return baselineMethodLabels().getOrDefault(method, "Baseline ${method}")
    }
    return labels.getOrDefault(tool, tool)
}

// Compact, readable label for a mapping strategy from a magma meta, mirroring the
// display names built in bin/utils.py (e.g. "U10D10", "U10D10+HiC-adultbrain").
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

// Make a string safe to use as a report id / output filename.
def safeName(s) {
    return s.toString().replaceAll('[^0-9A-Za-z._+-]', '_')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
