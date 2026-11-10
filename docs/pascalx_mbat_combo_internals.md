# PascalX and mBAT-combo: how they work in this pipeline

Both methods are gene-scoring methods: they take SNP-level GWAS p-values and aggregate them to a gene-level p-value. They sit alongside MAGMA and the mean-SNP-p-value baseline in the pipeline and produce the same output column format (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`) so everything downstream is interchangeable.

The key difference from MAGMA is that **PascalX and mBAT-combo do their own SNP-to-gene assignment** — they do not consume the pipeline's `.annot` file by default. However, both can be pointed at the pipeline's mapping when `pascalx_use_mapping` / `mbat_use_mapping` is true, in which case they score the same positional + eQTL + Hi-C sets that MAGMA uses.

---

## Shared upstream context

### What the pipeline has already done before these two processes run

1. **NORMALIZE** converts each raw GWAS file into a canonical two-column format: `SNP (CHR:POS:REF:ALT)` + `P`. Effect sizes (beta, SE, freq) are dropped at this stage. The normalized file is what MAGMA and PascalX consume.

2. **Mapping modules** (POSITIONAL_MAPPING, EQTL_MAPPING, HIC_MAPPING) build per-strategy pickle files and **MERGE** unifies them into a single `.annot` file per unique mapping combination. Each line in the `.annot` is:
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
| `mapping_annot` | Pipeline `.annot` file — only present when `pascalx_use_mapping = true` |
| `refpanel/` | Pre-built PascalX binary panel directory |
| `annotation` | Gene annotation TSV (gene_id chr start end strand symbol) |

**What `pascalx_score.py` does step by step:**

1. **Load reference panel** — `genescorer.chi2sum(...)` initialises the scoring engine; `load_refpanel()` memory-maps the `.db` files for all 22 chromosomes.

2. **Load gene positions** — `load_genome()` reads the annotation TSV and tells PascalX where each gene starts/ends. The Ensembl gene id is used as both the gene identifier and the symbol so output keys match MAGMA.

3. **Load GWAS p-values** — `load_GWAS()` reads the normalized two-column file. Column 0 is the SNP id (CHR:POS:REF:ALT), column 1 is P.

4. **SNP-to-gene mapping (two modes):**
   - **Default (positional window):** PascalX assigns SNPs to genes using a window of `params.pascalx_window` bp (default 50 000) around each gene body. This is entirely internal to PascalX — no `.annot` file is needed.
   - **Mapping mode (`pascalx_use_mapping = true`):** `annot_to_mapping()` converts the `.annot` file (one gene per line, SNPs in tab-separated columns) into a flat two-column `gene_id <TAB> snp_id` file. `load_mapping()` then overrides PascalX's positional assignment with these explicit pairs, so distal eQTL and Hi-C links are honoured.

5. **Score all genes** — `score_all()` computes the chi-squared mixture p-value for every gene that has at least one matching SNP in the reference panel, respecting the MAF cutoff (`params.pascalx_maf`, default 0.05) and LD approximation variance cutoff (`params.pascalx_varcutoff`, default 0.99).

6. **Write output** — `save_scores()` writes a raw `gene P` file; the script joins the SNP count returned by `score_all()` and gene positions from the annotation TSV, converts P to ZSTAT via the inverse normal CDF, and writes the shared `*.genes.out` format. NSNPS is the number of SNPs used by PascalX; NPARAM is set to 0 because no equivalent value is provided.

**Channel routing:**

```
run_pascalx_use_mapping = true   →  ch_scoring_input (trait × mapping combos, with .annot)
                                     id prefix: "pascalx_<trait>_<mapping_hash>"

run_pascalx_use_mapping = false  →  ch_trait_raw (one entry per trait, no .annot)
                                     id prefix: "pascalx_<trait>"
```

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

### Step 2 — GCTA fastBAT (mapping mode only)

In **mapping mode** (`mbat_use_mapping = true`) GCTA's `--mBAT-combo` flag cannot accept explicit SNP sets — it only takes a gene coordinate list. So the fastBAT p-value is obtained separately via `--fastBAT --fastBAT-set-list`, which does support arbitrary SNP sets.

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

Because GCTA's fastBAT runs a global LD-pruning step that allocates an LD matrix for *all* matched SNPs across the entire set-list before processing individual genes, large set-lists cause `std::bad_alloc`. With 2 000 gene sets the set-list can contain ~640 K unique SNPs → 153 K matched SNPs → LD matrix ~184 GB. To stay within the 200 GB job limit, the set-list is split into chunks of at most `params.mbat_fastbat_max_snps` (default 50 000) **unique SNPs** — not gene count. At 50 K unique SNPs per chunk, GCTA has at most ~12 K matched SNPs → LD matrix ~1 GB.

GCTA is then run once per chunk:

```bash
gcta64 --bfile EUR \
       --fastBAT <id>.ma \
       --fastBAT-set-list sets.chunk_NN.txt \
       --thread-num 8 \
       --out fastbat_sets.chunk_NN
```

The per-chunk `.fastbat` result files are concatenated (header from chunk 0, body-only from subsequent chunks) into a single `<id>.fastbat` table with one row per gene.

### Step 3 — mBAT quadratic form + ACAT combine (`mbat_combo_fork.R`)

`mbat_combo_fork.R` uses three statistical functions taken verbatim from the original mBAT.combo R package (Ang Li, University of Queensland): `ACATO`, `mbat_SVD`, and `allele_flip_gwas_beta`. The driver code that feeds them is new.

For each gene in the `.annot`:

1. **Intersect** the gene's SNPs with the GWAS `.ma` and the reference BIM file to get the final set of usable SNPs.

2. **Load genotypes** for those SNPs from the PLINK `.bed` file via `BEDMatrix` (memory-maps the BED, reads only the columns needed).

3. **Allele alignment** — `allele_flip_gwas_beta()` matches GWAS alleles to BIM alleles, flips betas where A1/A2 are swapped, and drops SNPs with allele frequency difference > 0.2 between the GWAS and the reference panel.

4. **LD matrix** — `R = cor(genotype_matrix)` computed for the aligned, position-sorted SNPs of this gene. This is the per-gene LD, not a global matrix.

5. **Eigendecomposition** — `eigen(R)` gives eigenvalues and eigenvectors.

6. **P_mBAT** — `mbat_SVD()` retains the top eigenvectors that explain `params.mbat_prop` (default 90%) of the variance, projects z-scores (beta/SE) onto them, and computes a chi-squared statistic with reduced degrees of freedom.

7. **P_fastBAT** — looked up from the concatenated GCTA output for this gene.

8. **P_mBATcombo** — `ACATO(c(P_fastBAT, P_mBAT))`: converts each p-value to a Cauchy statistic, averages them, converts back to a p-value via the Cauchy CDF.

The result table has one row per gene with columns: `Gene Chr Start End No.SNPs SNP_start SNP_end TopSNP TopSNP_Pvalue No.Eigenvalues Chisq_mBAT P_mBATcombo P_mBAT Chisq_fastBAT P_fastBAT`.

### Step 4 — Convert to shared output format (`mbat_to_genesout.py`)

The mBAT R output uses different column names than MAGMA. `mbat_to_genesout.py`:

- Finds the `P_mBATcombo` column (or falls back to any p-value column) by fuzzy name matching.
- Joins gene positions from the annotation TSV when the set-list mode omits position columns.
- Derives ZSTAT from P via the inverse normal CDF.
- Writes the shared `GENE CHR START STOP NSNPS NPARAM N ZSTAT P` format.

### Positional mode (`mbat_use_mapping = false`)

When `mbat_use_mapping` is false, the fastBAT + R steps are skipped entirely. GCTA's native `--mBAT-combo` is used with a gene coordinate list built from the annotation TSV:

```bash
awk -F'\t' '{print $2"\t"$3"\t"$4"\t"$1}' gene_annotation.tsv > gene_list.txt
gcta64 --bfile EUR \
       --mBAT-combo <id>.ma \
       --mBAT-gene-list gene_list.txt \
       --mBAT-wind 50 \
       --mBAT-print-all-p \
       --out <id>
```

GCTA assigns SNPs to each gene using a physical window (`params.mbat_wind` kb, default 50). The output `<id>.gene.assoc.mbat` is then passed directly to `mbat_to_genesout.py`. No R script is needed.

### Channel routing

```
mbat_use_mapping = true   →  ch_magma_params (trait × mapping combos, with raw GWAS + .annot)
                              id prefix: "mbat_<trait>_<mapping_hash>"

mbat_use_mapping = false  →  ch_trait_raw (one entry per trait, no .annot)
                              id prefix: "mbat_<trait>"
```

---

## Side-by-side comparison

| | PascalX | mBAT-combo (mapping mode) | mBAT-combo (positional mode) |
|---|---|---|---|
| **GWAS input** | Normalized (SNP + P only) | Raw GWAS (needs beta, SE, freq) | Raw GWAS (needs beta, SE, freq) |
| **Reference panel** | PascalX `.db`/`.idx.gz` (built from tped.gz) | PLINK `.bed/.bim/.fam` (1000G EUR) | PLINK `.bed/.bim/.fam` (1000G EUR) |
| **SNP-to-gene** | Positional window OR pipeline `.annot` | Pipeline `.annot` (explicit sets) | GCTA coordinate window |
| **LD computation** | Internally in PascalX (per gene) | GCTA fastBAT (chunked) + BEDMatrix per gene | Internally in GCTA |
| **Statistical test** | chi-squared mixture (eigenvalue-weighted) | ACAT(P_fastBAT, P_mBAT_SVD) | GCTA native mBAT-combo |
| **Effect sizes used** | No | Yes (z = beta/SE for P_mBAT) | Yes |
| **Runs per trait** | One per trait (own window) or one per trait×mapping | One per trait×mapping | One per trait |
| **Memory pressure** | Moderate (22 chromosomes × LD) | High (GCTA fastBAT LD matrix; chunked to ~12K SNPs) | Moderate |
