// Meta-analyse one scoring method's results of several GWAS on the same mapping
// (a samplesheet row with a list of GWAS files) with MAGMA's gene meta-analysis.
process GENE_META {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(genes_outs, stageAs: 'part?/*')

    output:
    tuple val(meta), path("${meta.id}.genes.out"), emit: genes_out
    path "versions.yml",                           emit: versions

    script:
    def inputs = genes_outs.collect { "\"${it}\"" }.join(' ')
    """
    mkdir -p meta_inputs
    files=""
    index=0
    for input in ${inputs}; do
        index=\$((index + 1))
        output="meta_inputs/\${index}.genes.out"
        awk 'BEGIN { OFS="\\t" }
            NR == 1 {
                for (i = 1; i <= NF; i++) {
                    if (\$i == "NSNPS") snps = i
                    if (\$i == "NPARAM") params = i
                    if (\$i == "CHR") chr = i
                }
                if (!snps || !params || !chr) { print "Missing CHR, NSNPS or NPARAM" > "/dev/stderr"; exit 1 }
            }
            NR > 1 {
                if (\$chr == "M") \$chr = "MT"
                if (\$snps == 0) \$snps = 1
                if (\$params == 0) \$params = 1
            }
            { print }
        ' "\$input" > "\$output"
        files="\${files}\${files:+,}\${output}"
    done

    magma --meta "genes=\$files" --out "${meta.id}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        magma: \$(magma --version | head -n1 | sed 's/^.*v//' | cut -d ' ' -f 1)
    END_VERSIONS
    """
}
