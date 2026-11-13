# Validation

This page answers two questions: do the pipeline's results agree with the original tools, and are they plausible? It covers what has been tested, what came out, and what is still open.

Every entry names the date and the data set.

## Summary

| Component | Compared with | Result | Status |
|---|---|---|---|
| TOM (CALCULATE_TOM) | nMAGMA's R/WGCNA script | identical 25,662 pairs, TOM correlation 1.0 (max diff 6.6e-14) | ✅ identical |
| PascalX `mapping` mode | PascalX `native` mode with the same window | gene scores r = 1.0 | ✅ identical |
| mBAT statistics (vendored `ACATO`, `mbat_SVD`, `allele_flip_gwas_beta`) | the authors' own example output (mBAT.combo repo, Chr22) | 386/386 genes: No.SNPs, TopSNP, No.Eigenvalues identical; P < 1.2e-13 relative | ✅ identical |
| mBAT speedup (R step) | original serial driver | PGC2 positional, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex: 1,880/1,880 genes identical each (280 via SVD per task; 155 / 130 cross-chromosome); P < 1.2e-11 relative | ✅ identical |
| mBAT-combo of the pipeline as a whole | GCTA's native `--mBAT-combo` (official implementation), PGC2, 0/10/50 kb | Spearman 1.0; identical significant genes (634 / 1,073 / 1,283); No.SNPs and No.Eigenvalues identical except ≤ 4 genes | ✅ equivalent |
| fastBAT in parallel | serial GCTA run | No.SNPs, Chisq, TopSNP identical; P ≤ 8e-6 relative (GCTA's own variation between thread counts) | ✅ |
| Methods among each other | MAGMA ↔ PascalX ↔ mBAT, 77 analyses | median ρ 0.79–0.91, no outliers | ✅ plausible |
| nMAGMA paper | numbers of significant genes in the paper | 91–100 % with Hi-C; 78 % for positional only | ⚠️ gap explained, see below |

## Changes that alter results on purpose

The following changes make the results differ from the original code. Each one is a fix, not a side effect:

| Change | Effect | Why |
|---|---|---|
| mBAT drops SNPs that are monomorphic in the panel | genes with such SNPs now get a score | the original driver crashed on them (`eigen()` with NA); GCTA drops them too |
| mBAT takes the gene's chromosome from the annotation | positional: 0 genes; eQTL+TOM / Hi-C+eQTL+TOM (PGC2, 2026-11-13): **2,684 / 2,341 genes** whose first SNP lies on another chromosome | eQTL/Hi-C/TOM sets can hold SNPs on other chromosomes (TOM passes on the SNPs of a co-expression partner). The old driver then found no Start/End for the gene, so it either produced no result or a row without a position |
| mBAT scores only genes in `gene_annotation.tsv` | 0–200 genes fewer per task (chrX, MT, PAR) | the same gene set as PascalX; MAGMA `--meta` rejected rows without a position |
| fastBAT skips sets that fail GCTA's frequency check | 15–22 genes per task | mBAT applies the same 0.2 cutoff, so these genes would have no result anyway |
| TOM β with the sign check, fixed for 3 tissues | Cortex, Hippocampus, Small Bowel | PyWGCNA chose β = 1 (see [mapping_strategies.md](mapping_strategies.md#soft-thresholding-power-tom_beta)) |
| Hi-C uses the BIM's SNP ids | more Hi-C SNPs are found | ids built from A1/A2 missed SNPs |
| mBAT: SVD fallback via the Gram matrix (2026-11-13) | 16 genes in 26 SCZ tasks get a result instead of none | LAPACK `dgesdd` sometimes does not converge ("error code 1"); the new path gives GCTA's value exactly (ENSG00000253322: 57 eigenvalues, P_mBAT 0.068679) |

The mBAT changes are described in detail in [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md#step-3--mbat-quadratic-form--acat-combine-mbat_combo_forkr).

## mBAT against the authors' code

**Source:** [Share-AL-work/mBAT.combo](https://github.com/Share-AL-work/mBAT.combo), last commit `5cfac52` from 2022-07-14, version 0.0.0.9000, no licence. This is the R prototype by the authors (Ang Li).

What the repo provides:

- **The statistical functions** `ACATO`, `mbat_SVD` and `allele_flip_gwas_beta`. They are **identical** in `bin/mbat_combo_fork.R`; only comments are missing (checked with a diff on 2026-11-13).
- **A driver `mBAT_combo()`.** It cannot run as published:
  - it uses an undefined `gene_pos`;
  - it overwrites the `gene_annotate` argument with a table without column names;
  - it writes its result only after `return()`, so it never writes it.

  It also needs precomputed per-gene LD matrices from GCTB (`.ldm.full`), and it assigns SNPs only through a window of ±50 kb. We therefore use only the functions, not this driver.
- **Example data with the expected result** (`inst/extdata`): LD for 433 genes on Chr22, a GWAS, the fastBAT output, and `mBAT_R_Chr22.txt` with 386 genes.

**Reference test (2026-11-13):**

- **Setup:** `results_manual_test/mbat_validation/upstream_example.R` loads the functions directly from `bin/mbat_combo_fork.R` and feeds them the authors' example data. It follows the steps of their driver one to one.
- **Result:** for all 386 genes, No.SNPs, TopSNP and No.Eigenvalues are identical, and P_fastBAT is identical. Chisq_mBAT, P_mBAT and P_mBATcombo differ by at most 1.2e-13 relative.
- **One extra gene:** the test scores FAM230A as well. The published result does not contain it, probably because the authors' window mapping does not assign it.

**What this test does not cover:**

1. **The LD source.** The authors read LD that GCTB precomputed (float32). We compute `cor()` from the PLINK genotypes (float64). Both are Pearson correlations of the genotypes, but they are not compared with each other here.
2. **The overall result against GCTA's native `--mBAT-combo`.** GCTA is the maintained official implementation of the paper. It can only score windows. This comparison is covered by the next section.

## mBAT against GCTA's native `--mBAT-combo`

**Setup (2026-11-13):**

- **Data:** PGC2 (daner, N = 82,315), 1000G EUR panel, the same `.ma` and the same gene annotation as the pipeline.
- **GCTA side:** `gcta64 --mBAT-combo --mBAT-gene-list --mBAT-wind {0,10,50}` with GCTA's defaults (`--diff-freq 0.2`, `--fastBAT-ld-cutoff 0.9`, `--mBAT-svd-gamma 0.9`).
- **Pipeline side:** the pipeline results of PGC2_Positional, PGC2_Positional10kb and PGC2_Positional50kb.
- **Scripts:** `results_manual_test/mbat_validation/run_gcta_native.sbatch.sh` and `compare_native.py`.

**Results:**

| Window | Genes GCTA / pipeline / both | same No.SNPs | Spearman (P_fastBAT, P_mBAT, P_mBATcombo) | median \|Δ −log10 p\| P_mBATcombo | P_mBATcombo < 2.5e-6 GCTA / pipeline / both |
|---|---|---|---|---|---|
| 0 kb | 39,001 / 44,331 / 39,001 | 39,000 | 1.0 / 1.0 / 1.0 | 4e-7 | 634 / 634 / 634 |
| 10 kb | 53,812 / 54,035 / 53,812 | 53,811 | 1.0 / 1.0 / 1.0 | 7e-7 | 1,073 / 1,073 / 1,073 |
| 50 kb | 54,339 / 54,395 / 54,338 | 54,334 | 1.0 / 1.0 / 1.0 | 7e-7 | 1,283 / 1,283 / 1,283 |

**Conclusion:** the pipeline's mBAT-combo is equivalent to the official implementation, including the LD computed with `cor()`. The remaining differences have known causes:

- **Genes only the pipeline scores:**
  - GCTA skips genes with 1 SNP (5,327 at 0 kb, 220 at 10 kb, 54 at 50 kb).
  - GCTA also skips genes with more than 10,000 SNPs ("Maximum limit is 10000"; 2 genes per window).
- **One gene only GCTA scored** (ENSG00000253322, 50 kb). LAPACK `dgesdd` did not converge for it. This is fixed by the Gram-matrix fallback (see the table above), and with it the gene gets GCTA's value exactly.
- **P_fastBAT** differs by more than 0.001 in −log10 p for 28 / 76 / 177 genes (max 0.11). The cause is GCTA itself, in set-list mode versus gene-list mode (LD pruning). P_mBAT differs in at most 3 genes.
- **Very small p values** (< 1e-14): R's `1 - pcauchy()` cannot resolve values below about 6.7e-16 (GCTA reports, e.g., 5.8e-16). This only matters for genes that are highly significant anyway.
- **TopSNP** differs for 3–4 % of genes. It is only a text column: GCTA computes the top SNP's p from beta/SE, the authors' R function takes the p column of the GWAS. When two SNPs are exactly tied, the R function writes `c("a","b")`.

## mBAT against GCTA's `--mBAT-set-list` (custom SNP sets)

**Why:** GCTA's `--mBAT-set-list` runs mBAT-combo on user-defined SNP sets, which is exactly what the pipeline's R step does. The option has been in the GCTA source since March 2023 (commit `334ac66`). It is in the official **GCTA 1.95.4** (website download `gcta-1.95.4-linux-x86_64.zip`, built 2026-10-13), but not in 1.94.1 (the GitHub release from 2022 and the newest version on bioconda), which rejects it as "invalid option".

**GCTA 1.95.4 (official binary; the reference for the genome-wide comparison):** stored under `/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/gcta_1.95.4/unz/gcta-1.95.4-linux-x86_64/gcta64`. It is a static binary with no dependencies. The website blocks script downloads with a JavaScript bot check, so download it in the browser.

**Own build from the GitHub source (2026-11-13, made before 1.95.4 was found):**

- **Source:** GCTA master, commit `c6bbbee` (2025-07-09). The binary still prints "v1.94.1".
- **Location:** `/nfs/scratch/DyHealthNet/gwasgeneassociationtesting/l.sima/gcta_master_build/`, with `src/`, `env/` and `build/gcta64`.
- **Build environment:** a conda env from conda-forge with `eigen=3.3.7` (the README requires exactly this version), mkl, mkl-include, mkl-devel, cmake, make, gxx 12, boost-cpp, zlib, sqlite, zstd, spectralib and gsl.
- **Build command:** `cmake -DCMAKE_PREFIX_PATH=$ENV -DCMAKE_POLICY_VERSION_MINIMUM=3.5` with `MKLROOT`, `EIGEN3_INCLUDE_DIR`, `BOOST_LIB` and `SPECTRA_LIB` set to the env, then `make`.
- **Running it:** the binary needs `LD_LIBRARY_PATH=$ENV/lib`.

**Inputs:** the same as the pipeline's mBAT step, i.e. the task's cut panel, `panel.ma` and the fastBAT set lists `sets.chunk_*.txt`. GCTA defaults throughout. Scripts: `results_manual_test/mbat_validation/run_gcta_setlist.sbatch.sh` and `compare_setlist.py`.

**Sample (295 genes of PGC2_eQTL_TOM_Hippocampus, sets ≤ 3,000 SNPs), own build against the pipeline:**

- No.SNPs and No.Eigenvalues are identical for 295/295 genes.
- Spearman is 1.0 for P_fastBAT, P_mBAT and P_mBATcombo.
- The median |Δ −log10 p| is below 5e-7.
- The largest difference is 0.04, for ENSG00000101365. That is the R precision floor: the pipeline reports 3.33e-16, GCTA 3.02e-16.

**Same sample with GCTA 1.95.4:**

- **Against the own build:** No.SNPs and No.Eigenvalues are identical for 295/295 genes. The p values differ by at most 2e-5 in −log10 p (float32 rounding), and most of them are identical.
- **Against the pipeline:** the same result as with the own build: Spearman 1.0, median |Δ −log10 p| ≤ 5e-7, and the largest difference is the R floor gene.
- **Run time:** 39 s with 4 threads.

**Genome-wide** (three PGC2 tasks: positional, eQTL+TOM Hippocampus, Hi-C+eQTL+TOM Cortex):

- **Job 7269691 (own build):** GCTA aborted with `std::bad_alloc` at the first set whose SNPs all fail its frequency check (ENSG00000224698). The sets of the pipeline's `<task>.fastbat_failed_sets.txt` (20–24 per task) are now dropped first; the pipeline has no result for them either.
- **Job 7269776 (own build):** cancelled after 75 min (4–38 % of the sets done) in favour of the official binary.
- **Job 7269866 (GCTA 1.95.4):** running. Output in `gcta_setlist_v1954/`.

## mBAT speedup

Checked on 2026-11-10 with task `mbat_555978` (SCZ daner).

- **Sample:** 257 genes, 14 of them through the SVD path.
- **Agreement:** the new driver with 8 workers agrees exactly with the original serial driver in genes, SNP counts, top SNPs and number of eigenvalues. P_mBAT and P_mBATcombo differ by less than 4e-14 relative.
- **Speed:** on this sample 1 min 56 s instead of 54 min 50 s. A whole task (44,985 genes) takes about 7 min with a peak of 19 GB. With the original driver, a task was estimated at one to several days.

## Agreement between methods

Run `results_mbat_combo`, 2026-11-12:

- **Data:** 77 analyses (SCZ: PGC1_Sweden, PGC2 and their meta-analysis; T2D Mahajan 2018b) with positional, eQTL, Hi-C and TOM mappings.
- **Measure:** Spearman ρ of −log10 p on the gene intersection.

| Pair | Median | Range |
|---|---|---|
| MAGMA ↔ PascalX | 0.91 | 0.82–0.95 |
| MAGMA ↔ mBAT | 0.91 | 0.78–0.92 |
| PascalX ↔ mBAT | 0.79 | 0.65–0.83 |

- A method that is broken, for example by an allele-alignment error, would give ρ ≈ 0. The lowest values (T2D, 10/50 kb windows) are lower for all three methods at once.
- λ_GC (MAGMA 1.6–4.0) rises with sample size, which is plausible for polygenic traits.
- **Conclusion:** the results are plausible and consistent with each other. This does **not** prove that they are identical to the original code.

## nMAGMA reproduction

The detailed comparison is in [nmagma_reproduction.md](nmagma_reproduction.md) (in German, as of 2026-10-05). It compares numbers of significant genes for SCZ, MAGMA, protein-coding genes only and Bonferroni correction:

- **Mappings with Hi-C:** 91–100 % of the paper's numbers.
- **Positional and positional + eQTL:** about 78 % (595 instead of 761).
- **Probable cause:** our PGC2 file contains all 52 sub-studies, while the paper used only the 49 European ones. The 49-EUR file is not publicly available.
- **Ruled out:** the gene definitions and the eQTL filter.

## Still open

1. ✅ **Full mBAT comparison** (job 7267463, 2026-11-12 – 2026-11-13, done): the original `git show HEAD:bin/mbat_combo_fork.R` against the new driver on 3 tasks.
   - **Positional** (done 2026-11-13): 1,880/1,880 identical (No.SNPs, TopSNP, No.Eigenvalues, P_fastBAT); P_mBAT / P_mBATcombo < 5e-13 relative. The original took 6 h 48 min for them (R step alone), peak 20 GB.
   - **eQTL+TOM Hippocampus** (done 2026-11-13): 1,880/1,880 identical, 280 via SVD; P < 1.1e-12 relative; 8 h 28 min with the original (R step alone), peak 22 GB. Of these, 155 genes are cross-chromosome: their statistics are identical too, but the original writes them **without Start/End and partly with a wrong chromosome** (e.g. ENSG00000101266, a chr20 gene, as chr 10; its first SNP is on chr 5). That is exactly the bug the new driver fixes (table above); the statistics themselves were never wrong.
   - **Hi-C+eQTL+TOM Cortex** (done 2026-11-13): 1,880/1,880 identical, 280 via SVD, 130 cross-chromosome; P_mBAT < 6.2e-13, P_mBATcombo < 1.2e-11 relative; 9 h 54 min with the original (R step alone), peak 30 GB.
   - **Conclusion:** the new driver reproduces the original exactly on all three mapping types; the only differences are the deliberate fixes in the table above.
   - **Run time on the same 1,880 genes** (R step only, same node type exbio-cpu, 2026-11-13; new driver: `run_new_timing.sbatch.sh`, job 7269496, inputs as in the module, i.e. the cut panel):

     | Task | Original (serial, full panel) | New, 1 worker | New, 8 workers (as in the pipeline) | Speedup serial / 8 workers | Peak memory original / new |
     |---|---|---|---|---|---|
     | Positional | 6 h 48 min | 2 min 51 s | 49 s | 143× / 504× | 20 GB / 1.5 GB |
     | eQTL+TOM Hippocampus | 8 h 28 min | 2 min 59 s | 49 s | 170× / 620× | 22 GB / 1.4 GB |
     | Hi-C+eQTL+TOM Cortex | 9 h 54 min | 3 min 14 s | 55 s | 184× / 650× | 30 GB / 1.5 GB |

     - The output with 1 and with 8 workers is byte-identical.
     - The sample is deliberately enriched with large sets (280 of 1,880 above 503 SNPs, the 5 largest up to ~19,900 SNPs), so these times are not a fraction of a whole task. A whole MBAT_COMBO task of the 2026-11-12 run (fastBAT + R step, 8 CPUs) took 25 / 30 / 37 min for these three tasks.
     - The speedup is large even for positional mapping: the original loses most of its time per gene (serial, per-gene SNP matching against ~10M GWAS / 25M panel SNPs, reading the full 3 GB `.bed` over NFS) and in `eigen()` on long genes (up to ~18,000 SNPs even at 0 kb). The authors' `mbat_SVD()` does not compute any decomposition itself; it receives it. The SVD in `ld_eigen()` is our addition.
     - Memory of the new driver is the largest single process measured by `/usr/bin/time`; with 8 forked workers the sum is higher (whole task: 19 GB, see [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md)).
   - **Sample:** 1,880 genes per task, stratified by set size, including the 5 largest sets (up to 19,877 SNPs) and 280 sets with more than 503 SNPs (SVD path). Script: `results_manual_test/mbat_validation/run_validation.sbatch.sh` (`prep.py`, `compare.py`).
   - Genes with monomorphic SNPs would have been excluded, because the original crashes on them. There were 0 in all three tasks.
2. **mBAT follow-ups** (assessment of 2026-11-13). The implementation is validated; these are refinements:
   - **Rerun MBAT_COMBO** so that the 16 genes of the SVD fallback get a result in the existing results. A change in `bin/` alone does not invalidate the Nextflow cache.
   - **ACAT precision:** use GCTA's special case for p < 1e-16 (`mbat_ACATO`), or compute with `pcauchy(lower.tail = FALSE)`. The R `ACATO()` has a floor of ~6.7e-16, so the most significant genes tie there. This changes results only for genes with P_mBATcombo < 1e-14.
   - **TopSNP ties:** the authors' function writes `c("a","b")` when two SNPs have exactly the same p. Writing only the first would be cleaner. It is a text column only.
   - **Cross-chromosome LD** (TOM and trans-eQTL/Hi-C sets): it is estimated from 503 people, so each correlation carries noise of about ±0.045, while the true value is ~0. A method question to test: set LD between chromosomes to 0, which makes R block-diagonal per chromosome. This would change results.
   - **Second data set against GCTA native:** so far only PGC2 (daner format) has been compared. T2D positional (a different GWAS format, so a different `.ma` build) would take about 30 min.
3. **Size of the deliberate changes:** count, per task, how many genes each change in the table above affects.
4. **Biological check:**
   - SZDB hits (`assets/szdb_prioritized_genes*.tsv`) on the gene intersection;
   - overlap with the top genes in `results_nmagma_paper_only`.
