// VEGAS2 (vegas2v2, https://vegas2.qimrberghofer.edu.au) gene-based test.
// The script is not packaged in any registry; it lives in the pipeline's bin/.
// Inputs: the -snpandp file from VEGAS2_GWAS_CONVERTER, and the -glist and the
// reference panel reduced to the GWAS SNPs (-custom) from VEGAS2_MAPPING_CONVERTER.
//
// Parallel by chromosome, inside the one task: vegas2v2 runs once per autosome of the
// gene list (its own -chr option), several at a time, and the per-chromosome
// outputs are merged in chromosome order. The result is the file a single run without
// -chr writes (that run also tests chromosomes 1-22 only, one after the other).
//   - Chromosomes with the most genes start first, so the largest one does not start
//     last and hold up the task.
//   - Each run works in its own folder named <time stamp><-out><chr>, so parallel runs
//     do not collide; each gets its own -out (<prefix>.chr<N>).
//   - Pass 1, runs at a time = task memory / --vegas_memory_per_run_gb, at most task.cpus.
//   - Pass 2, genes killed for memory: vegas2v2 draws all simulations of a gene as one
//     matrix (1e6 x SNPs, plus copies), so a gene with ~2,000 SNPs that needs 1e6
//     simulations takes ~50 GB, and a run killed for that only loses the gene (vegas2v2
//     goes on and exits 0). After pass 1, the genes of every chromosome whose log shows
//     "Killed" that are missing from its output are run again one at a time
//     (vegas2v2 -genelist), each with the whole task memory, and their lines are added to
//     the chromosome's output (after its other genes). Genes missing for too few SNPs are
//     run again too and give no line, as in pass 1.
//   - Genes killed in pass 2 as well do not fit in the task memory; they are listed in
//     <id>.vegas2.failed_genes.tsv (chromosome, gene, start, stop, panel SNPs in the
//     window) with a warning, and the task succeeds without them. A retry on the same
//     memory would fail the same way, so the task always finishes; more memory (VEGAS2
//     label or resourceLimits) lets more of them through.
//
// Notes on vegas2v2:
//   - It changes into its own timestamped working directory before reading the
//     inputs, so all input paths must be absolute (hence \$PWD/...).
//   - Its shebang is /usr/bin/perl; it is run with `perl` so the env's perl is used.
//   - It finds plink and R on PATH (both from environment.yml).
//   - It does not exit non-zero when a step fails, so each chromosome's output is
//     checked below; genes killed for memory are handled by pass 2 (above).
//   - -upper/-lower use meta.window, the same window VEGAS2_MAPPING_CONVERTER used to pick
//     the genes. vegas2v2 ignores strand (-lower extends the start, -upper the end),
//     so only symmetric windows are meaningful.
//   - Further options (e.g. '-max 10000000', '-top 10') can be set with ext.args in
//     conf/modules.config. Not '-chr' or '-genelist' (both set here per run).
process VEGAS2 {
    tag "${meta.id}"
    label 'process_xhigh'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(snpandp), path(glist), path(ref_panel)   // ref_panel: .bed, .bim and .fam

    output:
    tuple val(meta), path("${meta.id}.vegas2.out"), emit: results
    tuple val(meta), path("${meta.id}.vegas2.failed_genes.tsv"), emit: failed_genes, optional: true
    path "versions.yml",                            emit: versions

    script:
    def args       = task.ext.args ?: ''
    def window     = meta.window ?: 0
    def ref_prefix = ref_panel.find { f -> f.name.endsWith('.bed') }.getBaseName()
    def prefix     = "${meta.id}.vegas2"
    // Pass 1, parallel vegas2v2 runs: as many as the memory allows, at most one per CPU
    def mem_per_run = (params.vegas_memory_per_run_gb ?: 16) as int
    def by_memory   = task.memory ? Math.max(1, (task.memory.toGiga() as int).intdiv(mem_per_run)) : task.cpus
    def parallel    = Math.max(1, Math.min(task.cpus as int, by_memory))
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

    # Pass 1: one vegas2v2 per chromosome, ${parallel} at a time
    echo "vegas2v2 pass 1: ${parallel} chromosome runs at a time (${task.memory ?: 'no memory limit'}, ${task.cpus} CPUs, ${mem_per_run} GB per run)"
    VEGAS2=\$(command -v vegas2v2)
    export VEGAS2
    xargs -P ${parallel} -I {} sh -c '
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

    # Pass 2: genes of chromosomes whose log shows a run killed for memory, missing from
    # the chromosome's output -> retry_genes.txt (chr gene start stop)
    : > retry_genes.txt
    while read -r c; do
        if grep -qw 'Killed' ${prefix}.chr\$c.log; then
            { tail -n +2 ${prefix}.chr\$c.out 2>/dev/null || true; } \
                | awk '{ g = \$2; gsub(/"/, "", g); print g }' >| done_genes.txt
            awk -v c="\$c" 'FILENAME == ARGV[1] { done[\$1]; next }
                             \$1 == c && !(\$4 in done) { print c, \$4, \$2, \$3 }' done_genes.txt ${glist} >> retry_genes.txt
        fi
    done < chromosomes_sorted.txt

    # One gene at a time with the whole task memory; its lines go to its chromosome's output
    : > failed_genes.txt
    if [ -s retry_genes.txt ]; then
        echo "vegas2v2 pass 2: \$(wc -l < retry_genes.txt) genes of chromosomes with runs killed for memory, one at a time"
        while read -r c g start stop; do
            echo "\$g" > retry_\$g.genelist
            perl "\$VEGAS2" -G \
                -snpandp "\$PWD/${snpandp}" \
                -custom "\$PWD/${ref_prefix}" \
                -glist "\$PWD/${glist}" \
                -upper ${window} \
                -lower ${window} \
                -genelist "\$PWD/retry_\$g.genelist" \
                -out ${prefix}.retry_\$g \
                ${args} \
                > ${prefix}.retry_\$g.log 2>&1 < /dev/null
            echo "===== pass 2: gene \$g (chromosome \$c) ====="
            cat ${prefix}.retry_\$g.log
            if grep -qw 'Killed' ${prefix}.retry_\$g.log; then
                echo "\$c \$g \$start \$stop" >> failed_genes.txt
            elif [ -s ${prefix}.retry_\$g.out ]; then
                tail -n +2 ${prefix}.retry_\$g.out >> ${prefix}.chr\$c.out
            fi
        done < retry_genes.txt
    fi

    # Genes killed in pass 2 too: listed with the panel SNPs in their window, task goes on
    if [ -s failed_genes.txt ]; then
        awk -v w=${window} 'BEGIN { OFS = "\t"; print "CHR", "GENE", "START", "STOP", "NSNPS_WINDOW" }
            FILENAME == ARGV[1] { n++; chr[n] = \$1; gene[n] = \$2; lo[n] = \$3 - w; hi[n] = \$4 + w; cnt[n] = 0; next }
            { for (i = 1; i <= n; i++) if (\$1 == chr[i] && \$4 >= lo[i] && \$4 <= hi[i]) cnt[i]++ }
            END { for (i = 1; i <= n; i++) print chr[i], gene[i], lo[i] + w, hi[i] - w, cnt[i] }' \
            failed_genes.txt ${ref_prefix}.bim > ${meta.id}.vegas2.failed_genes.tsv
        echo "WARNING: \$(wc -l < failed_genes.txt) gene(s) were killed for memory even alone with the whole task memory (${task.memory ?: 'no limit'}) and are missing from ${prefix}.out; see ${meta.id}.vegas2.failed_genes.tsv:" >&2
        cat ${meta.id}.vegas2.failed_genes.tsv >&2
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
