// mBAT-combo gene-based association test. Builds the COJO .ma input from the raw
// GWAS (effect sizes are required and are not kept by the normalize step), then
// scores the pipeline's .annot SNP-to-gene mapping (positional + eQTL + Hi-C),
// like MAGMA. GCTA's --mBAT-combo cannot take custom SNP sets, so the fastBAT
// p-value comes from GCTA's set-based --fastBAT and the mBAT + ACAT combination is
// computed by the original authors' code (mbat_combo_fork.R) using LD from the
// reference panel. Distal eQTL/Hi-C SNPs are handled because LD is computed from
// genotypes, with no distance cutoff. The result is rewritten to the MAGMA
// .genes.out column format so it is interchangeable with the other gene-scoring
// methods downstream.
process MBAT_COMBO {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gwas_file), path(mapping_annot)
    path bfile
    path annotation

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    def bfile_prefix = bfile.find { it.name.endsWith('.bed') }.getBaseName()
    // Columns are found by header name; these 1-based indices are only fallbacks
    // for headers prepare_ma.py does not recognise, so unset ones are left out.
    def col_args = [
        'chr-col'          : params.chr_col,
        'pos-col'          : params.pos_col,
        'pval-col'         : params.norm_pval_col,
        'effect-allele-col': params.ma_effect_allele_col,
        'other-allele-col' : params.ma_other_allele_col,
        'freq-col'         : params.ma_freq_col,
        'beta-col'         : params.ma_beta_col,
        'se-col'           : params.ma_se_col,
    ].findAll { _flag, col -> col != null }.collect { flag, col -> "--${flag} ${col}" }.join(' ')
    def make_ma = """
    prepare_ma.py build \\
        --input "${gwas_file}" \\
        --output "${meta.id}.ma" \\
        --bim "${bfile_prefix}.bim" \\
        --num-samples ${meta.num_samples ?: 0} \\
        --sep \$'${params.sep}' \\
        ${col_args}

    # GCTA and the R driver drop SNPs whose GWAS frequency is missing or far from
    # the panel's; fill the missing ones from the panel instead.
    awk -F'\\t' 'NR > 1 && \$4 == "NA" { print \$1 }' "${meta.id}.ma" > freq_missing.snps
    if [ -s freq_missing.snps ]; then
        gcta64 \\
            --bfile "${bfile_prefix}" \\
            --extract freq_missing.snps \\
            --freq \\
            --thread-num ${task.cpus} \\
            --out panel_freq
        prepare_ma.py fill-freq \\
            --ma "${meta.id}.ma" \\
            --frq panel_freq.frq \\
            --output "${meta.id}.filled.ma"
        mv "${meta.id}.filled.ma" "${meta.id}.ma"
    fi
    """

    def max_entries = params.mbat_fastbat_max_entries ?: 80000

    // Score the pipeline's .annot SNP sets (eQTL/Hi-C aware). GCTA's --mBAT-combo
    // cannot take custom SNP sets, so the fastBAT p-value comes from GCTA's
    // set-based --fastBAT and the mBAT + ACAT combination is computed by the
    // original authors' code (mbat_combo_fork.R) using LD from the reference panel.
    """
    ${make_ma}

        # GCTA set-based fastBAT on the custom SNP sets -> P_fastBAT.
        # Chunk by total SNP-set pair count: GCTA fastBAT allocates an LD matrix of
        # n_entries^2 * 8 bytes where n_entries = total (SNP, gene-set) pairs found
        # in the BED.  Chunking by unique SNPs does not control this — a SNP in k
        # gene sets contributes k entries.  At 80K entries, the LD matrix is ~51 GB.
        annot_to_gcta_setlist.py \\
            --annot "${mapping_annot}" \\
            --output sets \\
            --max-entries ${max_entries}

        FIRST=1
        for chunk in sets.chunk_*.txt; do
            # Extract unique SNP IDs for this chunk (used by both --extract and .ma filter).
            grep -Ev '^ENSG|^END\$|^\$' "\${chunk}" | sort -u > "\${chunk%.txt}.extract"
            # Pre-filter GWAS .ma to chunk SNPs: GCTA reads the full .ma file into memory
            # before matching to genotype data; with 34M rows this can exhaust RAM when
            # combined with GCTA's internal LD buffers.  Filtering to ~50K rows first
            # avoids the allocation entirely.
            awk 'NR==FNR{a[\$1]=1;next} FNR==1||(\$1 in a)' \\
                "\${chunk%.txt}.extract" "${meta.id}.ma" > "\${chunk%.txt}.ma"
            # No GWAS SNP in any set of this chunk: GCTA would fail on the empty .ma.
            if [ "\$(wc -l < "\${chunk%.txt}.ma")" -le 1 ]; then
                echo "\${chunk}: no GWAS SNP in its sets, skipped" >&2
                continue
            fi
            gcta64 \\
                --bfile "${bfile_prefix}" \\
                --fastBAT "\${chunk%.txt}.ma" \\
                --fastBAT-set-list "\${chunk}" \\
                --extract "\${chunk%.txt}.extract" \\
                --thread-num ${task.cpus} \\
                --out "fastbat_\${chunk%.txt}"
            result="fastbat_\${chunk%.txt}.fastbat"
            if [ "\${FIRST}" -eq 1 ]; then
                cp "\${result}" "${meta.id}.fastbat"
                FIRST=0
            else
                tail -n +2 "\${result}" >> "${meta.id}.fastbat"
            fi
        done
        if [ "\${FIRST}" -eq 1 ]; then
            echo "ERROR: no GWAS SNP of ${meta.id}.ma is in any SNP set of ${mapping_annot}" >&2
            exit 1
        fi

        # mBAT (truncated-eigen quadratic form) + ACAT combine, via the authors'
        # functions, using LD from the panel for exactly the SNPs in each set.
        mbat_combo_fork.R \\
            --ma "${meta.id}.ma" \\
            --annot "${mapping_annot}" \\
            --bfile "${bfile_prefix}" \\
            --fastbat "${meta.id}.fastbat" \\
            --annotation "${annotation}" \\
            --prop ${params.mbat_prop} \\
            --out "${meta.id}.gene.assoc.mbat"

        mbat_to_genesout.py \\
            --input "${meta.id}.gene.assoc.mbat" \\
            --annotation "${annotation}" \\
            --out "${meta.id}" \\
            --num-samples ${meta.num_samples ?: 0}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gcta: \$( (gcta64 2>&1 || true) | grep -iom1 'version [0-9.]*' | sed 's/version //I' )
            python: \$(python --version | sed 's/Python //g')
            r-base: \$(R --version | head -n1 | sed 's/^R version //; s/ .*//')
    END_VERSIONS
    """
}
