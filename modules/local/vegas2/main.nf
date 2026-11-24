// VEGAS2 (vegas2v2, https://vegas2.qimrberghofer.edu.au) gene-based test.
// The script is not packaged in any registry; it lives in the pipeline's bin/.
// Inputs: the -snpandp file from VEGAS2_GWAS_CONVERTER, and the -glist and the
// reference panel reduced to the GWAS SNPs (-custom) from VEGAS2_MAPPING_CONVERTER.
//
// Notes on vegas2v2:
//   - It changes into its own timestamped working directory before reading the
//     inputs, so all input paths must be absolute (hence \$PWD/...).
//   - Its shebang is /usr/bin/perl; it is run with `perl` so the env's perl is used.
//   - It finds plink and R on PATH (both from environment.yml).
//   - It does not exit non-zero when a step fails, so the output is checked below.
//   - -upper/-lower use meta.window, the same window VEGAS2_MAPPING_CONVERTER used to pick
//     the genes. vegas2v2 ignores strand (-lower extends the start, -upper the end),
//     so only symmetric windows are meaningful.
//   - Further options (e.g. '-max 10000000', '-top 10', '-chr 22') can be set with
//     ext.args in conf/modules.config.
process VEGAS2 {
    tag "${meta.id}"
    label 'process_single'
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
    """
    # R's BLAS otherwise starts one thread per core of the node (seen: 40x CPU time)
    export OMP_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}

    perl \$(command -v vegas2v2) -G \\
        -snpandp \$PWD/${snpandp} \\
        -custom \$PWD/${ref_prefix} \\
        -glist \$PWD/${glist} \\
        -upper ${window} \\
        -lower ${window} \\
        -out ${meta.id}.vegas2 \\
        ${args}

    # vegas2v2 exits 0 even when it fails; require a header plus at least one gene
    if [ ! -s ${meta.id}.vegas2.out ] || [ \$(wc -l < ${meta.id}.vegas2.out) -lt 2 ]; then
        echo "ERROR: vegas2v2 produced no gene results (${meta.id}.vegas2.out missing or empty)" >&2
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
