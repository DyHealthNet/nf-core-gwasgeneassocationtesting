# Gene-scoring methods

A gene-scoring method takes the SNP-level GWAS results of a gene's SNPs and turns them into one gene-level p-value.

All methods write the same MAGMA `.genes.out` columns (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`). Because of that, the report, MultiQC and GENE_META treat every method the same way. How SNPs are assigned to genes is described in [mapping_strategies.md](mapping_strategies.md).

Legend used in this file:

- **Required**: the method does not run without it.
- **Recommended**: the default or the tested choice.
- **Optional**: change it only for a specific reason.

## Overview

| Method | Switch (default) | Statistic | GWAS input | LD from |
|---|---|---|---|---|
| MAGMA | `--run_magma` (**on**) | PC regression, SNP-wise mean | normalized (SNP + P) | PLINK panel (`bfile_dir`) |
| Baselines | `--baseline_methods` (**off**) | sum of χ², Fisher, Šidák min-p, mean p (tail-stable formulas since 2026-11-16, see [validation.md](validation.md#code-review-2026-11-step-1-2026-11-16)) | normalized | none (SNPs treated as independent) |
| PascalX | `--run_pascalx` (**off**) | weighted χ² sum, weights from LD eigenvalues | normalized | PascalX panel built from `bfile_dir` |
| mBAT-combo | `--run_mbat_combo` (**off**) | ACAT(P_fastBAT, P_mBAT) | raw GWAS with beta/SE | PLINK panel (`bfile_dir`) |
| fastBAT | `--run_fastbat` (**off**) | sum of the SNP χ², null distribution from the LD eigenvalues (LD pruned at r² > 0.9), exact p value | as mBAT-combo | as mBAT-combo |
| mBAT | `--run_mbat` (**off**) | z-scores projected on the top LD principal components (90 % of the variance), χ² with k df | as mBAT-combo | as mBAT-combo |

Every method scores the same merged `.annot` of a row, so the methods are compared on identical SNP sets. PascalX does this only in its default `mapping` mode.

At least one method must be on, otherwise the pipeline stops (`FATAL: At least one gene-scoring method must be enabled`).

**fastBAT and mBAT as methods of their own** (added 2026-11-13):

- **Where they come from:** mBAT-combo is the ACAT combination of two gene tests. The MBAT_COMBO task always computes both of them. `--run_fastbat` and `--run_mbat` report each part as a method of its own. Any combination of the three switches is allowed.
- **Cost:** one MBAT_COMBO task per GWAS × mapping computes all three from one LD matrix per set. MBAT_TO_GENESOUT only writes the chosen column as `.genes.out` (`mbat_to_genesout.py --p-column P_mBATcombo`, `P_fastBAT` or `P_mBAT`), so a reported part costs no extra LD work. Since 2026-11-14 fastBAT is computed in `bin/mbat_combo.py` too; GCTA is no longer used.
- **Ids and cache:** the MBAT_COMBO id stays `mbat_<hash>` whichever parts are reported, so `-resume` reuses existing tasks. The tools are `fastbat_<hash>` (label fastBAT) and `mbat-only_<hash>` (label mBAT).
- **What they show:**
  - fastBAT is strong when many SNPs carry effects in the same direction. It is the same kind of statistic as MAGMA's SNP-wise mean, PascalX's sum and the `meanchi2` baseline (which has no LD correction).
  - mBAT also detects "masking", i.e. effects of opposite sign at SNPs in LD that cancel in a sum. A gene found by mBAT but not by fastBAT is a masking candidate.
- **Gene set:** the same genes as mBAT-combo (see below).
- **Recommendation:** optional. They are useful to see which part drives an mBAT-combo hit. fastBAT will largely duplicate PascalX and MAGMA.

```mermaid
flowchart LR
    RAW(["Raw GWAS"]) --> NRM["NORMALIZE"] --> NORM[/"SNP · P"/]
    RAW --> MA["prepare_ma.py<br/>(beta · SE · freq)"]
    MAP["Mappings → MERGE"] --> ANNOT[/".annot<br/>gene → SNP set"/]
    NORM & ANNOT --> MAGMA & BASE["Baselines"] & PX["PascalX"]
    MA & ANNOT --> MB["mbat_combo.py<br/>fastBAT · mBAT · ACAT"]
    MAGMA & BASE & PX & MB --> OUT[/"*.genes.out"/] --> META["GENE_META<br/>(meta rows)"] & REP["Report / MultiQC"]
```

## Requirements per method

| Method | Required | Notes |
|---|---|---|
| MAGMA | Licensed binary `bin/magma` on `PATH`; PLINK panel `--bfile_dir` | MAGMA cannot go into a container, so `container = null` is set for MAGMA and GENE_META. **MAGMA is also required for meta rows** (several GWAS in one row), even when `--run_magma false`, because GENE_META uses `magma --meta`. |
| Baselines | – | `--baseline_methods 'meanchi2,fisher,minp'`. Each method runs as its own tool (`baseline-<method>`). |
| PascalX | `--bfile_dir` | Nothing to install by hand. BUILD_PASCALX builds the bundled PascalX v0.0.5 (`assets/pascalx-79ecec6.tar.gz`) in the module's conda environment. It applies the patch for non-rsID SNP ids along the way, because without it PascalX imports 0 SNPs. The panel is converted once (BUILD_PASCALX_REFPANEL) or reused from `--pascalx_refpanel_dir`. `docs/pascalx_env_setup.sh` is only the old manual route. |
| mBAT-combo, fastBAT, mBAT | Raw GWAS with effect allele, other allele, beta (or OR) and SE; Python (numpy, scipy, pandas; module conda environments); `--bfile_dir` | Columns are found by header name. `ma_*_col` are only fallbacks for headers that are not recognised, and they apply to every GWAS in the run. A missing allele frequency is taken from the panel. Since 2026-11-14 neither GCTA nor PLINK is needed. |

## Parameters and recommendations

| Parameter | Default | Recommendation |
|---|---|---|
| `--magma_maf`, `--magma_prune` | unset (MAGMA's own defaults, as in the nMAGMA paper) | **Recommended:** leave unset. |
| `--pascalx_mode` | `mapping` | **Recommended:** `mapping`, so PascalX is directly comparable with the other methods. `native` uses PascalX's own window (the row's `pos_window_up`) and only scores rows that use positional windows alone. |
| `--pascalx_maf` | 0.05 | **Recommended:** 0.05. If you lower it, go no further than 0.01 (see the MAF benchmark below). |
| `--pascalx_varcutoff` | 0.99 | **Recommended:** 0.99. Between 0.95 and 1.0 it barely changes the results (ρ ≥ 0.997). |
| `--pascalx_gpu` | false (`custom_nextflow.config`: **true**) | Optional. It needs a CUDA node; the setup is described in [resources_and_troubleshooting.md](resources_and_troubleshooting.md#pascalx). |
| `--mbat_prop` | 0.9 | **Recommended:** 0.9 (the default of the mBAT authors). |

`--mbat_fastbat_max_entries` (fastBAT chunk size for GCTA) was removed on 2026-11-14 together with GCTA. The fastBAT pruning cutoff is `mbat_combo.py --fastbat-r2` (default 0.9, as GCTA); it is not a pipeline parameter, but can be changed through `ext.args` of MBAT_COMBO in a `-c` config.

MAGMA truncation (`--magma_prune`) and PascalX truncation (`--pascalx_varcutoff`) are deliberately **not** kept in sync. Each method uses its own native default.

Moving both to "no truncation" changes the MAGMA–PascalX agreement only in the third decimal (r ≈ 0.82–0.85 either way). The remaining difference comes from the different statistics.

### PascalX MAF benchmark

The benchmark data:

- **Data:** AFib GWAS, positional ±10 kb (`merge_71cc35`), 1000G EUR with 503 people.
- **Run:** 2026-09.
- **Raw results:** `results_manual_test/maf_prune_bench/` (`runs.csv`, `report.html`).

| MAF | Genes vs 0.05 | Spearman vs 0.05 | Shared Bonferroni genes | Max Δ −log10 p |
|---|---|---|---|---|
| 0.10 | −554 | 0.93 | 90 % | 12.6 |
| **0.05** | – | 1 | 100 % | – |
| 0.01 | +262 | 0.91 | 88 % | 56.7 |
| 0.001 | +421 | 0.83 | 87 % | 56.7 |

- Lowering the MAF adds only 0.5–0.8 % more genes. At the same time it changes the scores of many genes that were already scored, in some cases strongly.
- With 503 panel samples, a SNP with MAF ≤ 0.001 appears only once or twice, so its LD cannot be estimated reliably. At MAF 0, SNPs that are monomorphic in the panel would also be included, and they have no LD at all.
- Memory (~160–170 GB) and run time barely change, so the reason to keep the MAF is result stability, not cost.

## Which genes each method scores

The methods do **not** score the same genes. All of them start from the same `.annot`, but each applies its own filters:

| A gene is missing when … | MAGMA | PascalX | mBAT |
|---|---|---|---|
| none of its SNPs is in GWAS ∩ panel | yes | yes | yes |
| it is not in `gene_annotation.tsv` (chrX, MT, PAR; autosomes only) | – | yes | yes |
| all of its SNPs have MAF < `pascalx_maf` | – | yes | – |
| all of its SNPs differ in allele frequency between GWAS and panel by > 0.2 | – | – | yes |
| all of its SNPs fail the allele check or are monomorphic in the panel | – | – | yes |

fastBAT and mBAT (`--run_fastbat`, `--run_mbat`) score exactly the genes of mBAT-combo; the column "mBAT" stands for all three.

**Compared with GCTA's own `--mBAT-combo`**, the pipeline also scores genes with only 1 SNP and genes with more than 10,000 SNPs. GCTA 1.94.1 skips both in its window mode. Until 2026-11-14 the pipeline lost sets with more than 20,000 SNPs (GCTA 1.94.1 `--fastBAT` ignored them: 17 Hi-C+eQTL+TOM Cortex genes); since fastBAT is computed in `mbat_combo.py`, sets of any size are scored. The mBAT part is equivalent to GCTA ([validation.md](validation.md#mbat-against-gctas-native---mbat-combo)); P_fastBAT now uses an exact p value instead of GCTA's saddlepoint approximation ([validation.md](validation.md#fastbat-in-python-clean-room-replacement-of-gcta---fastbat)).

SNPs that are monomorphic in the panel are dropped by mBAT before the LD step. Only if no SNP is left does the gene drop out.

**Why the filters differ.** Each filter protects the weak point of its own model:

- **MAGMA** prunes redundant SNPs itself through its PC regression. Rare SNPs do little damage there, so MAGMA has no MAF filter.
- **PascalX** computes the null distribution directly from the LD eigenvalues, so noisy LD of rare SNPs distorts its p-value.
- **mBAT** (as GCTA) uses the frequency check to catch allele, strand or population mismatches.
- PascalX and mBAT take gene positions from the annotation, which has autosomes only.

**What happens to the missing genes.** They are not filled in with p = 1:

- They are absent from that method's `genes.out`.
- The report shows them as "not scored in this run".
- GENE_META runs per method, and MAGMA `--meta` combines a gene from the parts it appears in.

Gene counts in the SCZ/T2D run of 2026-11-12:

- **PascalX**: 3,190 fewer genes than MAGMA for PGC2 positional (median 1 SNP) and 6,869 fewer for T2D. With 50 kb windows there is almost no difference.
- **mBAT**: 5–25 fewer genes for positional mappings and up to about 200 fewer for TOM mappings. For PGC2_eQTL_TOM_Hippocampus, 174 of the 195 missing genes are not in the annotation. They have many SNPs (median 116) because TOM gave them the SNPs of their co-expression partner.

**Recommendation:** compare methods only on the **gene intersection**. That applies to correlations and to hit counts against reference lists such as SZDB. Otherwise MAGMA gains an advantage just because it scores more genes.

## How well the methods agree

In the SCZ + T2D run of 2026-11-12 (77 analyses), the Spearman ρ of −log10 p on the gene intersection was:

| Pair | Median | Range |
|---|---|---|
| MAGMA ↔ PascalX | 0.91 | 0.82–0.95 |
| MAGMA ↔ mBAT | 0.91 | 0.78–0.92 |
| PascalX ↔ mBAT | 0.79 | 0.65–0.83 |

- Agreement is lowest for T2D and for the 10/50 kb windows, and there all three methods are lower together.
- λ_GC (MAGMA: 1.6–4.0) rises with sample size: PGC1_Sweden < PGC2 < PGC_meta.
- More on validation is in [validation.md](validation.md).

How PascalX and mBAT-combo work step by step is described in [pascalx_mbat_combo_internals.md](pascalx_mbat_combo_internals.md).
