// Build the vendored PascalX, patched for CHR:POS:REF:ALT SNP ids
process PASCALX_COMPILE {
    label 'process_medium'
    conda "${projectDir}/modules/local/pascalx/environment.yml"

    input:
    path source_archive

    output:
    path 'pascalx_runtime', emit: runtime

    script:
    """
    if [ -n "\${CONDA_PREFIX:-}" ]; then export PATH="\$CONDA_PREFIX/bin:\$PATH"; fi
    mkdir -p source pascalx_runtime/lib
    tar -xzf "${source_archive}" -C source
    cd source
    python - <<'PY'
from pathlib import Path
for filename, old, new in [
    ('python/PascalX/refpanel.py', "if L[1][0:2] == 'rs':", 'if len(L[1]) > 0:'),
    ('python/PascalX/genescorer.py', "and L[rscol][:2]=='rs':", 'and len(L[rscol]) > 0:'),
]:
    path = Path(filename)
    text = path.read_text()
    if text.count(old) != 1:
        raise SystemExit(f'Unexpected PascalX source: {filename}')
    path.write_text(text.replace(old, new))
PY
    export CPLUS_INCLUDE_PATH="\${CONDA_PREFIX}/include:\${CPLUS_INCLUDE_PATH:-}"
    make all CC="\${CXX:-g++}"
    cd python
    python hpstats.py
    python wchissum.py
    cp -r PascalX ../../pascalx_runtime/
    cp PascalX_hpstats*.so PascalX_core*.so ../../pascalx_runtime/
    cp ../build/lib/*.so ../../pascalx_runtime/lib/
    cd ../..
    export PYTHONPATH="\$PWD/pascalx_runtime:\${PYTHONPATH:-}"
    export LD_LIBRARY_PATH="\$PWD/pascalx_runtime/lib:\${LD_LIBRARY_PATH:-}"
    python - <<'PY'
import cffi, cupy, fastnumbers, matplotlib, numpy, pandas, progressbar
import scipy, seaborn, setuptools, sortedcontainers, tqdm
from PascalX import genome, genescorer, hpstats, mapper, refpanel, snpdb, tools, wchissum
from PascalX_core import ffi as core_ffi
from PascalX_hpstats import ffi as hpstats_ffi
from pathlib import Path
Path('smoke_gwas.tsv').write_text('1:123:A:G\\t0.01\\n')
scorer = genescorer.chi2sum()
scorer.load_GWAS('smoke_gwas.tsv')
assert '1:123:A:G' in scorer._GWAS, 'PascalX rejected the pipeline SNP ID'
print('PascalX and all required Python packages imported successfully')
PY
    plink --version
    """
}
