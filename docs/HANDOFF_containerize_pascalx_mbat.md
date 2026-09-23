# Handoff: containerize PascalX + mBAT-combo for reproducibility

Status as of 2026-06-12. This describes **what is done**, the **agreed next task**, and the
**validated facts** so the next session doesn't have to re-derive them.

---

## 1. Background — what was built earlier in this work

Four gene-scoring methods now exist: MAGMA, mean-SNP-pvalue (baseline), **PascalX**, **mBAT-combo**.
New/changed files:

- `bin/`: `gene_annotation_from_gtf.py`, `pascalx_build_refpanel.py`, `pascalx_score.py`,
  `prepare_ma.py`, `mbat_to_genesout.py`, `summarize_gene_scores.py`,
  `annot_to_gcta_setlist.py`, `mbat_combo_fork.R`.
- `modules/local/`: `prepare_gene_annotation/`, `build_pascalx_refpanel/`, `pascalx/`,
  `mbat_combo/`, `summarize_gene_scores/`.
- Modified: `workflows/gwasgeneassociationtesting.nf`, `conf/modules.config`, `conf/test.config`,
  `custom_nextflow.config`, `nextflow.config`, `nextflow_schema.json`.
- `docs/pascalx_env_setup.sh` (conda recipe for the hand-built PascalX env — to be superseded by the container).

Design notes (see also memory files `gene-scoring-methods-design`, `pascalx-env-setup`):
- **PascalX** default `pascalx_use_mapping=true`: scores the merged `.annot` (positional+eQTL+Hi-C)
  via PascalX `load_mapping()`, per (trait × mapping). `false` = PascalX positional window.
- **mBAT-combo** default `mbat_use_mapping=true`: GCTA's `--mBAT-combo` cannot take custom SNP sets
  (verified), so mapping mode = GCTA set-based `--fastBAT --fastBAT-set-list` for P_fastBAT +
  the original authors' `mbat_SVD()`/`ACATO()` (vendored verbatim in `bin/mbat_combo_fork.R`) for
  P_mBAT + combine, with LD computed per set from the panel (BEDMatrix). `false` = GCTA native
  coordinate-window mBAT-combo.
- **Conda solve fix already applied**: `custom_nextflow.config` + `nextflow.config` have a
  `conda { useMamba=true; createTimeout='2 h'; channels=[...] }` block (the system `conda` 23.1.0
  classic solver was timing out at 20 min).

## 2. The task for the next session

Make PascalX (and mBAT-combo) **reproducible via Apptainer containers**, replacing the hand-built
`~/.conda/envs/pascalx` env. **Decisions already made with the user:**
- Build method: **Apptainer `.def` → local `.sif`** (no registry). `docker` + `apptainer` + `singularity`
  are all available on the cluster; build with `apptainer build --fakeroot`, or fallback
  `docker build` then `apptainer build x.sif docker-daemon://x`.
- Scope: **both PascalX and mBAT-combo** (the two custom-only processes). The other modules already
  declare biocontainers; MAGMA stays a host binary (`container = null`).

**Crucial design fact (already confirmed):** Nextflow stages the pipeline's `bin/` onto `PATH`
*inside the container at runtime*. So all pipeline code — `bin/*.py`, `bin/mbat_combo_fork.R` (the
vendored R), modules, configs — stays editable and is **NOT** baked into the image. Only third-party
libraries (PascalX, gcta, R/Python packages, plink) and the **PascalX rsID patch** live in the image.
Editing a bin script needs no rebuild; only changing the patch or a pinned library version does.

Because Nextflow uses **one engine per run**, the pipeline will run under `-profile apptainer,slurm`
(not `conda,slurm`), so both custom-only processes need images.

## 3. Concrete steps

1. **`containers/pascalx-rsid.patch`** — committed unified diff against PascalX, relaxing the two
   rsID-only filters (the pipeline uses `CHR:POS:REF:ALT` ids, so unpatched PascalX imports 0 SNPs):
   - `python/PascalX/refpanel.py` ~line 140: `if L[1][0:2] == 'rs':` → `if len(L[1]) > 0:`
   - `python/PascalX/genescorer.py` ~line 228: `... and L[rscol][:2]=='rs':` → `... and len(L[rscol]) > 0:`
   (These are already applied in the clone at `~/code/PascalX` — generate the patch from there.)

2. **`containers/pascalx.def`** — conda/micromamba base (pin a digest). Conda-install (pin versions):
   `python plink numpy scipy pandas cffi matplotlib-base seaborn sortedcontainers tqdm progressbar2
   fastnumbers` + `gxx_linux-64`/`make` (or apt `g++ make libboost-all-dev`). Then:
   `git clone https://github.com/BergmannLab/PascalX.git`, `git checkout 79ecec6` (**v0.0.5**),
   apply `pascalx-rsid.patch`, `make all`, register libs (`echo /PascalX/build/lib >
   /etc/ld.so.conf.d/pascalx.conf && ldconfig` — this is what PascalX's own `Dockerfile` does, so no
   RPATH copy needed), `cd python && python setup.py install`. PascalX 0.0.5 works with numpy 2.x.

3. **`containers/mbat-combo.def`** — conda base, install (pin): `gcta>=1.94.1 r-base r-data.table
   r-dplyr r-bedmatrix r-optparse pandas numpy scipy`. Nothing custom — the vendored R + python
   scripts come from `bin/` at runtime. (BEDMatrix counts the bim A1 allele — already handled in the
   driver via `--bed-allele A1`.)

4. **`containers/build.sh`** — builds both `.sif` (apptainer `--fakeroot`; docker→convert fallback),
   to a configurable output dir.

5. **Wire modules → images.** Keep `conda` in the three module `main.nf` (portable intent); set the
   cluster SIF paths in `custom_nextflow.config` via `withName` overrides (mirrors the current conda
   override). **Remove** the existing `conda = '/nfs/.../envs/pascalx'` override:
   ```groovy
   process {
       withName: 'PASCALX|BUILD_PASCALX_REFPANEL' { container = '<sif_dir>/pascalx.sif' }
       withName: 'MBAT_COMBO'                     { container = '<sif_dir>/mbat-combo.sif' }
   }
   ```
   Add bind mounts for the reference data root: `apptainer.autoMounts = true` and, if needed,
   `apptainer.runOptions = '-B /nfs/data/DyHealthNet'`. The `apptainer` profile already exists.

6. **Docs**: point `docs/pascalx_env_setup.sh` users to `containers/build.sh` as the reproducible path.

## 4. Verification

- Build both SIFs from the committed recipes (no host state).
- `apptainer exec pascalx.sif python -c "from PascalX import genescorer; genescorer.chi2sum()"`.
- `apptainer exec mbat-combo.sif bash -c "gcta64 --version; Rscript -e 'library(BEDMatrix)'"`.
- End-to-end on a small chr22 fixture under `-profile apptainer,slurm`: `BUILD_PASCALX_REFPANEL` +
  `PASCALX` (mapping mode) → non-empty panel + `.genes.out`; `MBAT_COMBO` (mapping mode) → `.genes.out`.
- **Edit-applies check:** add a log line to a `bin/` script, re-run *without* rebuilding the SIF,
  confirm the change takes effect (proves code is runtime-staged, only libs are in the image).

## 5. Validated facts cheat-sheet (don't re-derive)

- PascalX = BergmannLab/PascalX **v0.0.5, commit 79ecec6**. Build: `make all` (needs g++/make/libboost/
  libquadmath) then `python setup.py install` **run from `python/`** (relative `../build/lib`).
- PascalX runtime `.so` (`libruben/libdavies/libwchissum.so`) must be on the loader path: either
  `ldconfig` via `/etc/ld.so.conf.d` (container) or copied into the env `lib/` (the conda-env hack).
- rsID filters are the hard blocker for `CHR:POS:REF:ALT` ids (see patch above).
- mBAT verified facts: `--mBAT-combo` ignores `--fastBAT-set-list`; `--mBAT-set-list` invalid; only
  `--fastBAT --fastBAT-set-list` accepts custom sets (→ P_fastBAT). Combo math is in
  `bin/mbat_combo_fork.R` (verbatim authors' `mbat_SVD`/`ACATO`).
- Cluster: apptainer 1.4.1, singularity 3.8.7, docker present. Ref data root: `/nfs/data/DyHealthNet/gwasgeneassociationtesting`.
- The full Apptainer plan is also at `~/.claude/plans/bubbly-moseying-shell.md`.

## 6. Open question for the user
- Where should the built `.sif` files live (a shared cluster path vs the repo work dir)? This sets the
  `container = '<sif_dir>/...'` paths in `custom_nextflow.config`.
- Upstream license: PascalX has no explicit LICENSE and we patch it; mBAT.combo R is vendored verbatim.
  Confirm before any public/nf-core release.
