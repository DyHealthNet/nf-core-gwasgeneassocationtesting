// PascalX reference panel from the PLINK panel, built once and reused by every PascalX run
process PASCALX_REFPANEL_CONVERTER {
    tag "pascalx_refpanel"
    label 'process_high'
    label 'process_long'

    conda "${projectDir}/modules/local/pascalx/environment.yml"

    input:
    path bfile
    path pascalx_runtime

    output:
    path "pascalx_refpanel", emit: refpanel
    path "versions.yml",     emit: versions

    script:
    def bfile_prefix = bfile.find { it.name.endsWith('.bed') }.getBaseName()
    """
    if [ -n "\${CONDA_PREFIX:-}" ]; then export PATH="\$CONDA_PREFIX/bin:\$PATH"; fi
    export PYTHONPATH="\$PWD/pascalx_runtime:\${PYTHONPATH:-}"
    export LD_LIBRARY_PATH="\$PWD/pascalx_runtime/lib:\${LD_LIBRARY_PATH:-}"
    python -c 'from PascalX import refpanel'
    mkdir -p pascalx_refpanel

    # PascalX tped input, 1/2-coded
    for chr in \$(seq 1 22); do
        plink \\
            --bfile "${bfile_prefix}" \\
            --chr \$chr \\
            --recode 12 transpose \\
            --out "pascalx_refpanel/EUR.chr\${chr}"
        gzip -f "pascalx_refpanel/EUR.chr\${chr}.tped"
    done

    # tped.gz -> .db / .idx.gz
    pascalx_refpanel_converter.py \\
        --prefix pascalx_refpanel/EUR \\
        --parallel ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(plink --version | head -n1 | sed 's/^PLINK //; s/ .*//')
        python: \$(python --version | sed 's/Python //g')
        PascalX: \$(python -c "import PascalX; print(getattr(PascalX, '__version__', 'NA'))")
    END_VERSIONS
    """
}
