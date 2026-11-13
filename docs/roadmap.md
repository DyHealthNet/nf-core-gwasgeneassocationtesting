# Open work

Planned work that is not done yet, with the decisions and facts already settled. The open validation steps are in [validation.md](validation.md#still-open).

## Containers for PascalX and mBAT-combo (Apptainer)

**Goal:** make PascalX and mBAT-combo reproducible with Apptainer images, so a run can use `-profile apptainer,slurm` instead of `conda,slurm`.

**Status (2026-11-12):** not started. The `containers/` directory does not exist yet.

- PascalX no longer needs a hand-built environment. BUILD_PASCALX builds it from `assets/pascalx-79ecec6.tar.gz` and applies the rsID patch.
- mBAT-combo runs in its module conda environment.

### Already decided

- **Build:** Apptainer `.def` → local `.sif`, with no registry. Build with `apptainer build --fakeroot`. The fallback is `docker build` followed by `apptainer build x.sif docker-daemon://x`.
- **What goes into the image:** only third-party libraries (PascalX v0.0.5 / commit 79ecec6 with the rsID patch, GCTA ≥ 1.94.1, PLINK, R with data.table, dplyr, BEDMatrix and optparse, plus pandas, numpy and scipy).
- **What stays out of the image:** the pipeline code (`bin/`, modules, configs). Nextflow puts `bin/` on the `PATH` inside the container at run time, so editing a script needs no rebuild.
- **MAGMA** stays a host binary (`container = null`).
- **Wiring:** `withName: 'PASCALX|BUILD_PASCALX_REFPANEL'` and `withName: 'MBAT_COMBO'` with `container = '<sif_dir>/…'` in `custom_nextflow.config`, plus `apptainer.autoMounts = true` and, if needed, `-B /nfs/data/DyHealthNet`.

### Verification once built

- `apptainer exec pascalx.sif python -c "from PascalX import genescorer; genescorer.chi2sum()"`
- `apptainer exec mbat-combo.sif bash -c "gcta64 --version; Rscript -e 'library(BEDMatrix)'"`
- A small end-to-end run (chr22) of BUILD_PASCALX_REFPANEL → PASCALX and MBAT_COMBO, both producing a non-empty `.genes.out`.
- Edit a `bin/` script and run again without rebuilding, to show that the change takes effect.

### Still to be decided

- Where the `.sif` files live: a shared cluster path or the work directory.
- **License:** PascalX has no explicit LICENSE and we patch it; the mBAT.combo R code is vendored verbatim. Clarify both before a public or nf-core release.

## Faster BUILD_REPORT_DATA

It is a single task of about 1 hour at the very end of a run (see [resources_and_troubleshooting.md](resources_and_troubleshooting.md)). It is the next candidate for shortening the wall time.
