# PascalX and mBAT-combo: how they work in this pipeline

Both methods are gene-scoring methods: they take SNP-level GWAS p-values and aggregate them to a gene-level p-value. They sit alongside MAGMA and the SNP-p-value baselines in the pipeline and produce the same output column format (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`) so everything downstream is interchangeable.

Both score the pipeline's merged `.annot`, the same positional + eQTL + Hi-C + TOM SNP sets that MAGMA uses.
- **mBAT-combo** always does this. GCTA's own coordinate-window mode is not used.
- **PascalX** does this in its default mode, `--pascalx_mode mapping`. With `native` it uses its own window instead (the row's `pos_window_up`), and then only rows with positional windows alone are scored.

The requirements, the parameters, the recommendations and which genes each method scores are described in [scoring_methods.md](scoring_methods.md). This page covers how the two methods work internally.

---

## Shared upstream context

### What the pipeline has already done before these two processes run

1. **NORMALIZE** converts each raw GWAS file into a canonical two-column format: `SNP (CHR:POS:REF:ALT)` + `P`. Effect sizes (beta, SE, freq) are dropped at this stage. The normalized file is what MAGMA and PascalX consume.

2. **Mapping modules** (POSITIONAL_MAPPING, EQTL_MAPPING, HIC_MAPPING, TOM_MAPPING) build per-strategy pickle files and **MERGE** unifies them into a single `.annot` file per unique mapping combination. Each line in the `.annot` is:
   ```
   ENSG00000XXXXX<TAB>chr:start:end<TAB>CHR:POS:REF:ALT<TAB>CHR:POS:REF:ALT ...
   ```
   This file is what the `mapping mode` of both PascalX and mBAT-combo consume.

3. **PREPARE_GENE_ANNOTATION** converts the GENCODE GTF into a flat TSV:
   ```
   gene_id  chr  start  end  strand  symbol
   ```
   This is used to fill position columns in outputs when the scoring tool does not provide them itself.

Neither PascalX nor mBAT-combo are chained off MAGMA — they branch off the raw GWAS input directly, which is why they can run in parallel with MAGMA.

---

## PascalX

### What it does

PascalX computes gene p-values by treating the set of SNP p-values inside a gene's window (or explicit SNP set) as a chi-squared mixture and using LD from a reference panel to account for correlations. The statistical model is a weighted sum of chi-squared variables; the weights come from the eigendecomposition of the LD matrix.

### Reference panel build (BUILD_PASCALX_REFPANEL)

PascalX needs its own binary reference panel format — it cannot read PLINK `.bed` files directly.

**Input:** the same EUR 1000 Genomes PLINK bfiles used by MAGMA (`bfile_dir`).

**What happens:**
1. PLINK recodes each autosome (chr 1–22) into transposed 1/2-coded genotypes: `EUR.chrN.tped`, then gzipped to `EUR.chrN.tped.gz`.
2. `pascalx_build_refpanel.py` calls `PascalX.refpanel.set_refpanel()` which reads each `.tped.gz` and writes `EUR.chrN.db` + `EUR.chrN.idx.gz` — PascalX's native binary format.

**Output:** a `pascalx_refpanel/` directory with 22 chromosome `.db`/`.idx.gz` pairs. This is cached as a pipeline output (`params.pascalx_refpanel_dir`) so the expensive conversion only happens once.

### Scoring (PASCALX process)

**Inputs per task:**
| Input | Description |
|---|---|
| `meta` | Task metadata: `id`, `trait_id`, `num_samples` |
| `gwas_file` | Normalized GWAS (SNP + P columns, CHR:POS:REF:ALT IDs) |
| `mapping_annot` | Pipeline `.annot` file — used in `mapping` mode (default) |
| `refpanel/` | Pre-built PascalX binary panel directory |
| `annotation` | Gene annotation TSV (gene_id chr start end strand symbol) |

**What `pascalx_score.py` does step by step:**

1. **Load reference panel** — `genescorer.chi2sum(...)` initialises the scoring engine; `load_refpanel()` memory-maps the `.db` files for all 22 chromosomes.

2. **Load gene positions** — `load_genome()` reads the annotation TSV and tells PascalX where each gene starts/ends. The Ensembl gene id is used as both the gene identifier and the symbol so output keys match MAGMA.

3. **Load GWAS p-values** — `load_GWAS()` reads the normalized two-column file. Column 0 is the SNP id (CHR:POS:REF:ALT), column 1 is P.

4. **SNP-to-gene mapping (two modes):**
   - **`mapping` (default):** `annot_to_mapping()` converts the `.annot` file (one gene per line, SNPs in tab-separated columns) into a flat two-column `gene_id <TAB> snp_id` file. `load_mapping()` then overrides PascalX's positional assignment with these explicit pairs, so distal eQTL and Hi-C links are honoured.
   - **`native`:** PascalX assigns SNPs itself, using a window of the row's `pos_window_up` bp around each gene body (`--window`). No `.annot` is needed; only window-only rows are scored.

5. **Score all genes** — `score_all()` computes the chi-squared mixture p-value for every gene that has at least one matching SNP in the reference panel, respecting the MAF cutoff (`params.pascalx_maf`, default 0.05) and LD approximation variance cutoff (`params.pascalx_varcutoff`, default 0.99).

6. **Write output** — `save_scores()` writes a raw `gene P` file; the script joins the SNP count returned by `score_all()` and gene positions from the annotation TSV, converts P to ZSTAT via the inverse normal CDF, and writes the shared `*.genes.out` format. NSNPS is the number of SNPs used by PascalX; NPARAM is set to 0 because no equivalent value is provided.

**Ids:** one task per trait × mapping, id `pascalx_<hash>`. The hash is the same as for the MAGMA task of that row, with the prefix swapped.

---

## mBAT-combo

### What it does

mBAT-combo computes three p-values per gene and then combines them:

- **P_fastBAT** — GCTA's set-based test: projects the SNP chi-squared statistics onto the top eigenvectors of the LD matrix and computes a chi-squared p-value with a reduced degrees of freedom.
- **P_mBAT** — the truncated-eigendecomposition quadratic form (from the original mBAT.combo authors): converts betas to z-scores and performs a quadratic form chi-squared test using the LD eigendecomposition.
- **P_mBATcombo** — ACAT (Aggregated Cauchy Association Test) combination of P_fastBAT and P_mBAT. This is the final reported p-value.

mBAT-combo requires **effect sizes** (beta, SE, allele frequencies) in addition to p-values, because P_mBAT uses the actual z-scores (beta/SE), not just p-values. This is why it reads the *raw* GWAS file rather than the normalized one.

### Step 1 — Build the COJO `.ma` file (`prepare_ma.py`)

The normalized GWAS file has only SNP id and p-value; it does not carry beta, SE, or allele frequencies. `prepare_ma.py` reads the **raw** GWAS file and emits the eight-column GCTA COJO format:

```
SNP  A1  A2  freq  b  se  p  N
```

- Columns are found **by header name**, with the same aliases as `normalize` (shared in `bin/snp_matching.py`), so GWAS files with different layouts can be scored in one run. The `chr_col`, `pos_col`, `norm_pval_col` and `ma_*_col` params are only 1-based fallbacks for headers that are not recognised, and they apply to every GWAS of the run.
- `SNP` is the reference panel's id, assigned by `match_to_reference` against the `.bim` exactly as in `normalize` (allele order and strand do not matter). Strand-flipped variants get complemented alleles, so GCTA and `mbat_combo_fork.R` align them to the panel.
- `A1` = effect allele: the allele named by a tagged header (`Effect_A2`, `beta_a1`, `Freq_A2`, ...), else the `effect_allele` / `ea` / `a1` column. `A2` = the other allele.
- `b` = beta; an odds-ratio column (`OR`) is converted to b = ln(OR). `se` = standard error, `p` = p-value.
- `freq` = A1 frequency. Ricopili/PGC `FRQ_U_<n>` (controls) is preferred over `FRQ_A_<n>` (cases); a frequency of the other allele is turned into 1 - freq. Variants without a frequency (no column, or NA) get the **reference-panel** frequency (`gcta64 --freq`, then `prepare_ma.py fill-freq`): GCTA and the R driver both drop SNPs whose GWAS and panel frequencies differ by more than 0.2, so a missing value would drop them.
- `N` = `meta.num_samples` from the samplesheet.
- Rows with a missing or invalid allele, effect, SE or p-value are skipped, and so are variants not in the panel. The step fails if no variant matches the panel. A fastBAT chunk whose SNP sets contain no GWAS SNP is skipped.

The file is read in chunks of 2M rows, so it scales to multi-GB inputs.

### Step 2 — GCTA fastBAT

GCTA's `--mBAT-combo` flag cannot accept explicit SNP sets — it only takes a gene coordinate list. So the fastBAT p-value is obtained separately via `--fastBAT --fastBAT-set-list`, which does support arbitrary SNP sets.

**`annot_to_gcta_setlist.py`** converts the `.annot` file into GCTA's set-list format:

```
ENSG00000XXXXX
1:123456:A:G
1:123457:C:T
END

ENSG00000YYYYY
...
END
```

Because GCTA's fastBAT runs a global LD-pruning step that allocates an LD matrix for *all* matched SNPs across the entire set-list before processing individual genes, large set-lists cause `std::bad_alloc`. With 2 000 gene sets the set-list can contain ~640 K unique SNPs → 153 K matched SNPs → LD matrix ~184 GB. To stay within the 200 GB job limit, the set-list is split into chunks of at most `params.mbat_fastbat_max_entries` (default 80 000) **SNP–set entries**. A SNP that is in k sets counts k times, because GCTA's LD matrix grows with the number of entries, n² × 8 bytes (80 K entries ≈ 51 GB). Chunking by gene count or by unique SNPs does not limit this.

`annot_to_gcta_setlist.py` gets the `.ma` (`--ma`): every set is restricted to SNPs present in the GWAS and sets left empty are dropped, because GCTA fastBAT aborts with `std::bad_alloc` on a set without any GWAS SNP, taking the whole chunk down.

Before the chunks run, the panel and the `.ma` are cut down once per task to the SNPs of all sets (`panel.snps`, ~5M of the panel's 25M variants; `plink --extract --keep-allele-order --make-bed` → `panel.bed`, ~0.6 GB instead of 3.2 GB). `--keep-allele-order` matters: PLINK 1.9 would otherwise make A1 the minor allele, and Step 3 aligns the GWAS to the `.bim` A1/A2. This one PLINK call on the full panel takes ~45 s and ~18 GB; before, `fastbat_run.py` did that same full-panel subset in **every** chunk (~30 s and ~18 GB each, 75–145 chunks per task).

The chunks then run in parallel, `task.cpus` at a time, each single-threaded (`xargs -P`): on the cut panel one chunk takes ~8 s and ~0.3 GB. Scores match the old serial run (No.SNPs, Chisq and TopSNP identical; GCTA's 1- vs 8-thread runs differ in P by at most 8e-6 relative, GCTA's own numerics).

Each chunk runs through `fastbat_run.py`, which subsets the (already cut) panel and the `.ma` to the chunk's SNPs once and calls

```bash
gcta64 --bfile <chunk panel> \
       --fastBAT <chunk>.ma \
       --fastBAT-set-list sets.chunk_NN.txt \
       --extract <chunk SNPs> \
       --out fastbat_sets.chunk_NN
```

If GCTA still aborts (e.g. all SNPs of a set are removed by its own allele-frequency check), the driver bisects the chunk until it isolates the offending sets, skips them and lists them in `fastbat_sets.chunk_NN.failed_sets.txt` (collected into `<id>.fastbat_failed_sets.txt`).

What the skipped sets are (checked on the SCZ daner run, 2026-11-10): 15–22 genes per task out of ~44 000, almost all with 1–4 SNPs. Every one of their SNPs has a GWAS frequency more than 0.2 away from the EUR panel's (0.23–0.42), so GCTA's frequency check empties the set, and an empty set is the same `bad_alloc` as a set without GWAS SNPs. The `--ma` filter cannot catch this because it does not compare frequencies. It is not an allele-orientation bug in the `.ma` (1 997 of 2 000 sampled SNPs agree with the panel); the SNPs cluster in known hard regions (SMN 5q13, LCR22 22q11, 16p11, 7q11, 4p16). Step 3 applies the same 0.2 cut-off (`no_AF = FALSE`), so these genes would get no mBAT-combo result anyway.

The per-chunk `.fastbat` result files are concatenated (header from chunk 0, body-only from subsequent chunks) into a single `<id>.fastbat` table with one row per gene.

### Step 3 — mBAT quadratic form + ACAT combine (`mbat_combo_fork.R`)

`mbat_combo_fork.R` uses three statistical functions taken verbatim from the original mBAT.combo R package (Ang Li, University of Queensland): `ACATO`, `mbat_SVD`, and `allele_flip_gwas_beta`. The driver code that feeds them is new.

It reads the cut panel and `panel.ma` from Step 2 (the same SNPs the full files would give for these sets). Genes are scored in `task.cpus` forked workers (`--threads`, `parallel::mclapply`; BLAS pinned to one thread), largest sets first in many small blocks; each gene is independent, and the output keeps the `.annot` gene order.

For each gene in the `.annot`:

1. **Intersect** the gene's SNPs with the GWAS `.ma` and the reference BIM file to get the final set of usable SNPs. This is done once for all genes with one vectorised `match()`; a per-gene `intersect()` against ~10M GWAS and 25M panel SNPs cost O(N) per gene.

2. **Load genotypes** for those SNPs from the PLINK `.bed` file via `BEDMatrix` (memory-maps the BED, reads only the columns needed).

3. **Allele alignment** — `allele_flip_gwas_beta()` matches GWAS alleles to BIM alleles, flips betas where A1/A2 are swapped, and drops SNPs with allele frequency difference > 0.2 between the GWAS and the reference panel.

4. **LD matrix** — `R = cor(genotype_matrix)` computed for the aligned, position-sorted SNPs of this gene. This is the per-gene LD, not a global matrix.

5. **Eigendecomposition** — `eigen(R)` gives eigenvalues and eigenvectors (`ld_eigen()`). For sets with more SNPs `n` than panel samples `N` (503 for EUR), `R` has rank < `N`, and its non-zero eigenpairs are taken from the SVD of the standardised `N × n` genotypes (`R = X'X`, values `d²`, vectors `V`). That is the same decomposition at O(n·N²) instead of O(n³), without building the `n × n` matrix; `mbat_SVD()` only uses eigenvalues > 1e-10, so the missing zero eigenpairs do not change it. Sets with `n ≤ N`, or with a monomorphic SNP, use the original `cor()` + `eigen()`. If LAPACK's `dgesdd` does not converge ("error code 1": 16 genes in 26 SCZ tasks, 2026-11-13), the driver takes the same eigenpairs from the `N × N` Gram matrix `G = XXᵀ` with `eigen()`, using `V = Xᵀ U Λ^(-1/2)`. It logs "SVD did not converge … using the Gram-matrix eigen path". For ENSG00000253322 this gives GCTA's value exactly.

   Why it matters: large sets are not specific to the extensions. Long genes already have them in positional mapping. Set sizes after the GWAS/panel filter (No.SNPs of the mBAT output), PGC2, run 2026-11-12, counted 2026-11-13:

   | Mapping | genes | median SNPs | max | > 503 (SVD path) | > 1,000 | > 10,000 | Σ(n/1000)³ (relative `eigen()` cost) |
   |---|---|---|---|---|---|---|---|
   | Positional 0 kb | 44,331 | 18 | 18,372 | 2,269 (5 %) | 891 | 3 | 24,500 |
   | Positional 10 kb | 54,035 | 85 | 18,535 | 2,785 (5 %) | 976 | 3 | 26,100 |
   | Positional 50 kb | 54,395 | 358 | 19,023 | 11,462 (21 %) | 1,799 | 3 | 38,400 |
   | eQTL+TOM Hippocampus | 45,037 | 24 | 18,372 | 3,805 (8 %) | 1,282 | 13 | 67,600 |
   | Hi-C+eQTL+TOM Cortex | 44,563 | 34 | 19,850 | 4,844 (11 %) | 2,303 | 78 | 302,500 |

   - The cubic `eigen()` cost is dominated by the few largest sets: the 3 positional genes above 10,000 SNPs alone account for a large part of it.
   - Hi-C+eQTL+TOM costs about 12× as much as positional 0 kb, and eQTL+TOM about 3×.
   - Before the GWAS filter the `.annot` sets are 2–3× larger. Positional 0 kb has up to 43,537 panel SNPs per gene, which would mean a 15 GB `R` plus 15 GB of eigenvectors.

   Measured on task mbat_555978 (SCZ daner, 2026-11-10): on 257 sampled genes (14 of them through the SVD path) the new driver with 8 workers matched the old serial one exactly in genes, SNP counts, top SNPs and eigenvalue counts, and in P_mBAT / P_mBATcombo to < 4e-14 relative, in 1 min 56 s instead of 54 min 50 s (both on the full panel). The 20 largest genes (after the GWAS/frequency filter up to 9 784 SNPs) took 48 s and 1.9 GB together. The whole task (44 985 genes, 7.9M SNP-gene pairs, cut panel, 8 workers) takes **7 min** with a peak of **19 GB** (sum of PSS over all workers).

   Memory with forked workers: R's garbage collector writes to every page it marks, so each worker slowly copies the parent's whole R heap. The first version (per-gene data frames, full `bim`/`.ma` tables, BEDMatrix reading the 5–25M variant names as column names) had a 9 GB parent and peaked at 66 GB, which got one task killed for running out of memory at the 64 GB limit. The driver now keeps only the used rows and columns, stores the pairs as integer vectors with per-gene offsets, opens BEDMatrix with `n`/`p` so it reads no names, and calls `gc()` before forking: a 1 GB heap, the same output byte for byte.

   Monomorphic SNPs: a SNP that is monomorphic in the 503 panel samples (or has missing genotypes) gives `NA` in `cor()`, and `eigen()` then stops the whole script. The original driver has the same failure, because `eigen()` is outside its `tryCatch`. In the first SCZ run with the speedup, 6 of 7 tasks failed on it. Such SNPs are now dropped before the LD step, as GCTA does, and an error in one gene is logged and skips only that gene.

   Gene chromosome: an eQTL/Hi-C set can hold SNPs on other chromosomes than its gene (e.g. ENSG00000265566 on chr17 with 144 of its 145 SNPs on chr11). The driver used to take the chromosome of the set's first SNP, so `mbat_SVD()` found no Start/End for such a gene (eQTL/Hi-C: up to one per SCZ task; with TOM, which passes on the SNPs of co-expression partners: 2,341–2,684 genes per PGC2 task), and `mbat_to_genesout.py`, splitting on any whitespace, dropped the empty fields and shifted the row (a SNP id as STOP, Chisq as P), which MAGMA's `--meta` in GENE_META rejected. Now the chromosome comes from the gene annotation, and the converter reads tabs and fills missing positions from the annotation.

   Gene set: only genes of `gene_annotation.tsv` are scored, the same set PascalX scores (`load_genome`). The `.annot` also has chrX, MT and PAR (`ENSGR…`) genes, which the autosome-only annotation lacks; their own SNPs are not in the EUR panel, but trans-eQTL/Hi-C SNPs on autosomes gave them an mBAT score without a position (up to ~90 per SCZ task), and MAGMA's `--meta` rejected those rows ("too few values"). MAGMA's own output only has chromosomes 1–22, so it does not score them either. The driver logs how many genes it skips; `mbat_to_genesout.py` also drops position-less rows as a safeguard.

   Before this change the R step of a task was estimated at one to several days, beyond the 20 h `process_long` limit. The manual AFib test (`results_manual_test/run_mbat_mode_a.sh`) needed ~8 h for it with 16 parallel workers; its single 26-minute serial run had not finished (no "Wrote ..." line in `mbat_fork.log`).

6. **P_mBAT** — `mbat_SVD()` retains the top eigenvectors that explain `params.mbat_prop` (default 90%) of the variance, projects z-scores (beta/SE) onto them, and computes a chi-squared statistic with reduced degrees of freedom.

7. **P_fastBAT** — looked up from the concatenated GCTA output for this gene.

8. **P_mBATcombo** — `ACATO(c(P_fastBAT, P_mBAT))`: converts each p-value to a Cauchy statistic, averages them, converts back to a p-value via the Cauchy CDF.

The result table has one row per gene with columns: `Gene Chr Start End No.SNPs SNP_start SNP_end TopSNP TopSNP_Pvalue No.Eigenvalues Chisq_mBAT P_mBATcombo P_mBAT Chisq_fastBAT P_fastBAT`.

### How GCTA computes mBAT-combo, compared with this pipeline

Source: `main/mbat.cpp` and `main/sbat.cpp` of [jianyangqt/gcta](https://github.com/jianyangqt/gcta), read on 2026-11-13. The method itself is described in the mBAT-combo paper (Li et al., Am J Hum Genet 2023). The GCTA manual (yanglab.westlake.edu.cn/software/gcta, section mBAT-combo) only lists the options; it does not describe the implementation, and it could not be reached on 2026-11-13.

| Step | GCTA `--mBAT-combo` | Pipeline |
|---|---|---|
| LD | `C = XᵀX`, normalised to a correlation, of the centred panel genotypes, in **float32** | `cor()` of the panel genotypes, in float64 (the same Pearson correlation) |
| Eigen-decomposition | full `n × n` `SelfAdjointEigenSolver` (Eigen library), O(n³), for every set size. The function is called `svdDecomposition`, but it does not compute an SVD | `eigen()` for n ≤ 503; for n > 503 the SVD of the 503 × n genotypes (O(n·503²)), with a fallback through the Gram matrix |
| Truncation | eigenvalues > 1e-10, keep the top ones until `--mBAT-svd-gamma` (0.9) of their sum | identical (the authors' `mbat_SVD()`) |
| Statistic | z = beta/SE, χ² = Σ (uₖᵀz)² / λₖ, df = k | identical |
| fastBAT | in the same run, on the LD pruned at \|r\| > 0.9 | separate GCTA `--fastBAT --fastBAT-set-list` run with the same cutoff |
| ACAT | `mbat_ACATO`, with a special case for p < 1e-16 | the authors' `ACATO()` in R; no special case, so the floor is ~6.7e-16 |
| Genes with 1 SNP | skipped in window mode (the gene's first and last SNP are the same, and the code treats that as an empty gene) | scored |
| Genes > 10,000 SNPs | v1.94.1 (our version): skipped. In the current source this is only a warning | scored |
| Custom SNP sets | `--mBAT-set-list`: in the source since March 2023 (commit `334ac66`) and in the official binary **1.95.4** (GCTA website, built 2026-10-13). Not in 1.94.1 (GitHub release 2022, bioconda): "invalid option" (tested 2026-11-13) | the reason the pipeline runs the R step (it uses the bioconda GCTA 1.94.1) |

**Conclusion:** the mathematics are the same, which the comparison in [validation.md](validation.md#mbat-against-gctas-native---mbat-combo) confirms (Spearman 1.0). The only real algorithmic difference is the decomposition of large sets. GCTA always decomposes the full `n × n` matrix, so a TOM/Hi-C set with 43,537 SNPs would need a 7.6 GB float32 matrix and O(n³) time. This is why GCTA warns about sets above 10,000 SNPs. Even a GCTA built from the current source with `--mBAT-set-list` would therefore be slower than the R step on the large sets of the extensions.

**Run time, GCTA native against the pipeline** (PGC2, whole genome, 2026-11-13). GCTA ran with 16 threads on exbio-cpu. The pipeline numbers are the MBAT_COMBO tasks of the 2026-11-12 run with 8 CPUs; they include the 1-SNP genes and the genes above 10,000 SNPs that GCTA skips.

| Window | GCTA: wall / CPU time | Pipeline task: wall (fastBAT + R) / of it R step / CPU upper bound (8 × wall) |
|---|---|---|
| 0 kb | 27 min / 5.4 h | 25 min / 8.5 min / 3.3 h |
| 10 kb | 30 min / 6.4 h | 39 min / 11.5 min / 5.2 h |
| 50 kb | 64 min / 15.1 h | 56 min / 22 min / 7.5 h |

- The wall times are similar. Per CPU hour the pipeline is about 1.5–2× more efficient, and the gap grows with the window.
- Why the R step is that fast:
  1. **SVD for sets above 503 SNPs** instead of a full `n × n` eigen-decomposition. At 50 kb many genes are above 503 SNPs.
  2. **Genes run in 8 independent worker processes.** GCTA parallelises only inside a gene (OpenMP loops and the Eigen library) and reached only 12–14 of its 16 cores.
- Most of the pipeline task is the fastBAT step, and that is GCTA itself.
- Bioconda has only GCTA 1.93.2beta and 1.94.1 (checked 2026-11-13), so `--mBAT-set-list` is not available through conda. GCTA 1.95.4 has it, but only as a download from the GCTA website (behind a browser bot check, so it cannot be fetched by a script). Moving the pipeline to it would therefore mean shipping the binary. It would also be slower than the R step on large sets, because GCTA always decomposes the full `n × n` matrix.

### Step 4 — Convert to shared output format (`mbat_to_genesout.py`)

The mBAT R output uses different column names than MAGMA. `mbat_to_genesout.py`:

- Finds the `P_mBATcombo` column (or falls back to any p-value column) by fuzzy name matching.
- Joins gene positions from the annotation TSV when the set-list mode omits position columns.
- Derives ZSTAT from P via the inverse normal CDF.
- Writes the shared `GENE CHR START STOP NSNPS NPARAM N ZSTAT P` format.

### Ids

One task per trait × mapping, id `mbat_<hash>`. The hash is the same as for the MAGMA task of that row, with the prefix swapped.

---

## Side-by-side comparison

| | PascalX | mBAT-combo |
|---|---|---|
| **GWAS input** | Normalized (SNP + P only) | Raw GWAS (needs beta, SE; freq filled from the panel if missing) |
| **Reference panel** | PascalX `.db`/`.idx.gz` (built from the PLINK panel) | PLINK `.bed/.bim/.fam` (1000G EUR), cut once per task to the set SNPs |
| **SNP-to-gene** | Pipeline `.annot` (`mapping`, default) or own window (`native`) | Pipeline `.annot` (explicit sets) |
| **LD computation** | Internally in PascalX (per gene) | GCTA fastBAT (chunked) + BEDMatrix per gene |
| **Statistical test** | chi-squared mixture (eigenvalue-weighted) | ACAT(P_fastBAT, P_mBAT) |
| **Effect sizes used** | No | Yes (z = beta/SE for P_mBAT) |
| **Runs** | One per trait × mapping | One per trait × mapping |
| **Memory** | High: every worker holds its own copy of GWAS + mapping (see [resources_and_troubleshooting.md](resources_and_troubleshooting.md#pascalx)) | Moderate: ~10.5 GB `.ma` build, ~18 GB one-off panel cut, ~0.3 GB per fastBAT chunk; 64 GB requested |
