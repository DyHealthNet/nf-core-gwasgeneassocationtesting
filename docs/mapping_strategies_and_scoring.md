# SNP-to-gene mappings and gene-scoring methods

This pipeline separates **how SNPs are assigned to genes** (mapping strategies) from
**how a gene's SNPs are turned into a gene-level statistic** (scoring methods). Any
combination can be run, and every scoring method emits the same MAGMA `.genes.out`
column layout so results are directly comparable.

```
                 ┌──────────────┐
  positional ──▶ │              │
  eQTL       ──▶ │    MERGE     │──▶  <mapping>.annot ──▶  MAGMA
  Hi-C       ──▶ │  (union of   │                          baselines (meanchi2 / fisher / minp / meanp)
  TOM        ──▶ │   SNP sets)  │                          PascalX   (pascalx_mode = 'mapping')
                 └──────────────┘                          mBAT-combo
```

## Mapping strategies

Each strategy is enabled **per samplesheet row** by filling in its columns; leaving them
empty skips it. Rows that share the same mapping parameters are deduplicated via MD5
short ids, so an expensive mapping runs once and is reused.

| Strategy | Enabled by | What it does |
| --- | --- | --- |
| Positional | `pos_window_up`, `pos_window_down` | SNPs within a base-pair window around the gene body |
| eQTL | `eqtl_tissue_file` (+ `eqtl_pval_thresh`, `eqtl_tss_thresh`) | SNPs that are significant eQTLs of the gene |
| Hi-C | `hic_path` (+ `hic_*`) | SNPs in regulatory elements physically contacting the promoter |
| **TOM (nMAGMA)** | **`tom_expression_file`** (+ `tom_threshold`, `tom_beta`) | **eQTL SNPs propagated across strongly co-expressed genes** |

### TOM — the nMAGMA co-expression network

This implements the co-expression half of
[nMAGMA](https://doi.org/10.1093/bib/bbaa298) (Yang, Chen & Zhao, *Briefings in
Bioinformatics* 2020). It runs in two stages:

1. **`CALCULATE_TOM`** builds a WGCNA topological overlap matrix from a tissue
   expression matrix and extracts every gene pair with `TOM >= tom_threshold`
   (0.15 in the paper). This is the Python port of nMAGMA's
   `Calcu_TOM_extract_signifgenepairs.R`; it reproduces the R/WGCNA implementation
   exactly (identical pairs, TOM correlation 1.0, max abs difference ~7e-14).
2. **`TOM_MAPPING`** propagates eQTL SNPs across those pairs: for every pair
   `(g1, g2)` with at least one eQTL SNP between them, **both** genes receive the
   union of both genes' eQTL SNPs. A gene with no eQTLs of its own therefore
   inherits its co-expressed partner's — which is the point of the expansion.

Because the propagation operates on eQTL SNPs, **a row using `tom_expression_file`
must also set `eqtl_tissue_file`**; the pipeline stops with an explanatory error
otherwise.

Splitting the two stages means the expensive TOM (a dense *n × n* matrix over the
most-variable genes) is computed once per expression matrix and reused across every
trait and eQTL configuration that references it.

#### Expression matrix format

A TSV with **genes in rows** (first column = gene id) and **samples in columns**:

```
Description   GTEX-1117F-3226-SM-5N9CT   GTEX-111FC-3126-SM-5GZZ2   ...
MT-RNR2       78170.0                    56000.0                    ...
PTGDS         12034.5                    9981.2                     ...
```

Gene ids may be **gene symbols** (as in GTEx-derived matrices) or Ensembl gene ids.
Symbols are resolved to Ensembl ids against the GENCODE GTF in `TOM_MAPPING`, since
the rest of the pipeline is keyed by Ensembl id. Symbols the GTF does not know are
skipped and counted in the log — worth checking, because a GTF much older than the
expression data will not recognise newer symbols.

#### Soft-thresholding power (beta)

`tom_beta` sets WGCNA's soft-thresholding power. If left empty it is chosen
automatically to reach `--tom_rsquared_cut` (0.85). **WGCNA falls back to the largest
tested power when no power reaches that cutoff**, which otherwise looks like a
successful fit — the pipeline warns loudly in that case and writes the full fit table
to `<outdir>/tom/<id>.sft.tsv` so you can pick a `tom_beta` explicitly for a rerun.

#### TOM parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `--tom_threshold` | 0.15 | Minimum topological overlap for a pair to count (per-row override: `tom_threshold`) |
| `--tom_cut_height` | 110000 | Sample-outlier clustering cut height (nMAGMA's value) |
| `--tom_rsquared_cut` | 0.85 | Target scale-free-topology R² for automatic beta selection |
| `--tom_variance_quantile` | 0.8 | Keep the top 20% most variable genes |

## Gene-scoring methods

Enable any combination; each result is reported as its own "tool" and compared in the
MultiQC reports.

| Method | Enable with | Notes |
| --- | --- | --- |
| MAGMA | `--run_magma` (default on) | PCA-regression on the merged `.annot` |
| Baselines | `--baseline_methods` | One or more of `meanchi2`, `fisher`, `minp`, `meanp`; unset = off |
| PascalX | `--run_pascalx` | LD-aware; see the mode switch below |
| mBAT-combo | `--run_mbat_combo` | GCTA set-based fastBAT + mBAT |

### Baseline methods (several at once)

`--baseline_methods` takes a comma-separated list; **each method runs as its own task
and is reported as its own tool** (`baseline-<method>`), so they can be compared
against each other and against MAGMA/PascalX/mBAT in the same report.

| Value | Statistic |
| --- | --- |
| `meanchi2` (default) | MAGMA-lite: sum of per-SNP χ², no LD correction |
| `fisher` | Fisher's combined test, `-2·Σ log(p) ~ χ²(2n)` |
| `minp` | Šidák-corrected minimum p-value |
| `meanp` | Naive mean of raw p-values (not a calibrated p-value) |

```bash
--baseline_methods 'meanchi2,fisher,minp'
```

All of these assume independent SNPs — they are deliberately simple reference points
for the LD-aware methods, not competitors to them.

### PascalX: native vs mapping mode

`--pascalx_mode` selects how PascalX assigns SNPs to genes:

| Mode | Command | Behaviour |
| --- | --- | --- |
| `mapping` (**default**) | `--pascalx_mode mapping` | Scores the pipeline's merged `.annot` (positional + eQTL + Hi-C + TOM) — the same input MAGMA and mBAT-combo receive, so all tools are directly comparable on identical SNP sets. |
| `native` | `--pascalx_mode native` | PascalX does its own positional-window assignment, using each row's `pos_window_up` as the window. |

In `native` mode the workflow only feeds PascalX **window-only samplesheet rows**
(no eQTL, no Hi-C), because PascalX's window logic cannot express those links —
rows with eQTL/Hi-C mappings are skipped rather than silently scored as
positional-only.

Both modes were benchmarked and produce **identical gene scores when the window
definitions match** (Pearson r = 1.0), confirming the mapping-file path faithfully
reproduces PascalX's own window logic.

### PascalX on GPU

`--pascalx_gpu` switches PascalX's per-gene linear algebra from numpy to cupy. The
process declares `accelerator = 1`, which cloud/Kubernetes executors honour. **Nextflow's
SLURM executor ignores `accelerator`**, so on SLURM the GPU partition and `--gres=gpu:1`
have to be set in the cluster config — `custom_nextflow.config` does this for the
`PASCALX` process (partition `exbio-gpu`, 4 workers, 160 GB host RAM). It requires a
CUDA-capable node and cupy in the PascalX environment.

Note that with `--pascalx_gpu`, `bin/pascalx_score.py` switches multiprocessing to the
`spawn` start method (CPU runs keep the default `fork`),
which is required to avoid a deadlock when CUDA contexts are inherited across
`fork()`. `spawn` loses fork's copy-on-write sharing, so each worker holds its own
copy of the SNP-gene mapping — with large mappings, reduce `--parallel`/`task.cpus`
or raise the memory request accordingly.

### PascalX / MAGMA truncation settings

Both tools truncate the eigen-decomposition of the per-gene SNP correlation matrix,
keeping components until a share of the variance is reached, but they feed the result
into different statistics (weighted χ² sum vs. PCA-regression F-test). They are
therefore **not** kept in sync and each uses its own native default:

| Parameter | Default | Tool |
| --- | --- | --- |
| `--magma_prune` | unset | MAGMA's own default is used (max accepted: 0.9999) |
| `--pascalx_varcutoff` | 0.99 | PascalX's own default |

Empirically, moving both to "no truncation" changes MAGMA-vs-PascalX agreement only
in the third decimal (r ≈ 0.82–0.85 either way): the residual disagreement comes from
the different underlying statistic, not from this parameter.

## Example samplesheet

```csv title="samplesheet.csv"
gwas_phenocode,gwas_file,num_samples,pos_window_up,pos_window_down,eqtl_tissue_file,eqtl_pval_thresh,eqtl_tss_thresh,hic_path,hic_max_interaction_distance,min_hic_score,hic_promoter_upstream,hic_promoter_downstream,hic_resolution,tom_expression_file,tom_threshold,tom_beta
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,,,,,,,,,,,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.v7.signif_variant_gene_pairs.txt.gz,,,,,,,,,,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.v7.signif_variant_gene_pairs.txt.gz,,,,,,,,,/data/GTEx_v8_Cortex_Expression.txt,0.15,24
```

Row 3 adds the nMAGMA co-expression expansion on top of the positional + eQTL mapping
of row 2, so the three rows give a clean ablation of what the network step contributes.
