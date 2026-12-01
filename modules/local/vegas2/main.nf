// VEGAS2 (vegas2v2, https://vegas2.qimrberghofer.edu.au) gene-based test.
// The script is not packaged in any registry; it lives in the pipeline's bin/.
// Inputs: the -snpandp file from VEGAS2_GWAS_CONVERTER, and the -glist and the
// reference panel reduced to the GWAS SNPs (-custom) from VEGAS2_MAPPING_CONVERTER.
//
// Parallel by chromosome, inside the one task: vegas2v2 runs once per autosome of the
// gene list (its own -chr option), up to task.cpus at a time, and the per-chromosome
// outputs are merged in chromosome order. The result is the file a single run without
// -chr writes (that run also tests chromosomes 1-22 only, one after the other).
//   - Chromosomes with the most genes start first, so the largest one does not start
//     last and hold up the task.
//   - Each run works in its own folder named <time stamp><-out><chr>, so parallel runs
//     do not collide; each gets its own -out (<prefix>.chr<N>).
//
// Notes on vegas2v2:
//   - It changes into its own timestamped working directory before reading the
//     inputs, so all input paths must be absolute (hence \$PWD/...).
//   - Its shebang is /usr/bin/perl; it is run with `perl` so the env's perl is used.
//   - It finds plink and R on PATH (both from environment.yml).
//   - It does not exit non-zero when a step fails, so each chromosome's output is
//     checked below. An R simulation killed for memory only drops that gene, so a
//     "Killed" in any log fails the task with 137 (retried with more memory).
//   - -upper/-lower use meta.window, the same window VEGAS2_MAPPING_CONVERTER used to pick
//     the genes. vegas2v2 ignores strand (-lower extends the start, -upper the end),
//     so only symmetric windows are meaningful.
//   - Further options (e.g. '-max 10000000', '-top 10') can be set with ext.args in
//     conf/modules.config. Not '-chr' (set here per run) or '-genelist' (vegas2v2
//     refuses it together with -chr).
process VEGAS2 {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(snpandp), path(glist), path(ref_panel)   // ref_panel: .bed, .bim and .fam

    output:
    tuple val(meta), path("${meta.id}.vegas2.out"), emit: results
    path "versions.yml",                            emit: versions

    script:
    def args       = task.ext.args ?: ''
    def window     = meta.window ?: 0
    def ref_prefix = ref_panel.find { f -> f.name.endsWith('.bed') }.getBaseName()
    def prefix     = "${meta.id}.vegas2"
    """
    # One BLAS thread per vegas2v2 run: the runs are the parallelism. R's BLAS otherwise
    # starts one thread per core of the node (seen: 40x CPU time)
    export OMP_NUM_THREADS=1
    export OPENBLAS_NUM_THREADS=1

    # Autosomes of the gene list, most genes first
    awk '\$1 ~ /^([1-9]|1[0-9]|2[0-2])\$/ { n[\$1]++ } END { for (c in n) print n[c], c }' ${glist} \\
        | sort -k1,1nr | cut -d' ' -f2 > chromosomes.txt
    if [ ! -s chromosomes.txt ]; then
        echo "ERROR: no genes on chromosomes 1-22 in ${glist}" >&2
        exit 1
    fi
    sort -n chromosomes.txt > chromosomes_sorted.txt

    # One vegas2v2 per chromosome, ${task.cpus} at a time
    VEGAS2=\$(command -v vegas2v2)
    export VEGAS2
    xargs -P ${task.cpus} -I {} sh -c '
        perl "\$VEGAS2" -G \\
            -snpandp "\$PWD/${snpandp}" \\
            -custom "\$PWD/${ref_prefix}" \\
            -glist "\$PWD/${glist}" \\
            -upper ${window} \\
            -lower ${window} \\
            -chr {} \\
            -out ${prefix}.chr{} \\
            ${args} \\
            > ${prefix}.chr{}.log 2>&1
    ' < chromosomes.txt

    # Logs of all runs into the task log, in chromosome order
    while read -r c; do
        echo "===== chromosome \$c ====="
        cat ${prefix}.chr\$c.log
    done < chromosomes_sorted.txt

    # An R simulation killed for memory (genes with many SNPs and 1e6 simulations need
    # >10 GB) is skipped by vegas2v2 without an error, and the gene is missing from the
    # output. Exit 137 instead, so the task is retried with more memory (conf/base.config)
    if grep -lw 'Killed' ${prefix}.chr*.log >&2; then
        echo "ERROR: vegas2v2 runs were killed (out of memory?) in the logs above; genes would be missing" >&2
        exit 137
    fi

    # vegas2v2 exits 0 even when it fails: every chromosome must have written its
    # output (header, plus a line per gene with SNPs)
    while read -r c; do
        if [ ! -s ${prefix}.chr\$c.out ]; then
            echo "ERROR: vegas2v2 wrote no output for chromosome \$c (${prefix}.chr\$c.out); end of its log:" >&2
            tail -n 20 ${prefix}.chr\$c.log >&2
            exit 1
        fi
    done < chromosomes_sorted.txt

    # Merge: the header once, then the genes of each chromosome in chromosome order
    head -n 1 ${prefix}.chr\$(head -n 1 chromosomes_sorted.txt).out > ${prefix}.out
    while read -r c; do
        tail -n +2 ${prefix}.chr\$c.out >> ${prefix}.out
    done < chromosomes_sorted.txt

    # Require a header plus at least one gene
    if [ \$(wc -l < ${prefix}.out) -lt 2 ]; then
        echo "ERROR: vegas2v2 produced no gene results (${prefix}.out has no genes)" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vegas2: 2
        perl: \$(perl -e 'print substr(\$^V, 1)')
        r-base: \$(R --version | head -1 | sed 's/R version //; s/ .*//')
        plink: \$(plink --version | sed 's/^PLINK v//; s/ .*//')
    END_VERSIONS
    """
}
