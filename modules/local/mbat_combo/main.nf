// mBAT-combo on the .annot, from the raw GWAS (needs effect sizes). GCTA's --mBAT-combo cannot
// take custom SNP sets, so P_fastBAT comes from set-based --fastBAT and P_mBAT + ACAT from
// mbat_combo_fork.R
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
    // Fallback column indices for unrecognised headers, unset ones left out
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

    # Missing GWAS frequencies from the panel, else GCTA and the R driver drop the SNPs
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

    """
    ${make_ma}

        # Chunks by SNP-set pairs, LD matrix = n^2 * 8 bytes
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

        # mBAT + ACAT with the authors' functions, LD from the panel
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
