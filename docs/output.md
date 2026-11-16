# nf-core/gwasgeneassociationtesting: Output

## Introduction

This document describes the output produced by the pipeline. Results are compared in the interactive Streamlit report (`report_app/`), which reads the `report_data/` bundle.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.


## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/). Its results are written to the following directories (`<id>` is the first 12 hex digits of an MD5 over every setting of the step, see [usage.md](usage.md#analysis-ids)):

- [Normalization, mappings and annotation](#normalization-mappings-and-annotation): `normalized_gwas/`, `gene_annotation/`, `pos/`, `eqtl/`, `hic/`, `tom/`, `merge/`
- [Gene scores](#gene-scores): `magma/`, `mean_snp_pvalue/` (baselines), `pascalx/`, `mbat_combo/`, `fastbat/`, `mbat/`, plus the PascalX build and panel
- [Interactive report data](#interactive-report-data): a Parquet bundle for the Streamlit report in `report_app/`
- [MultiQC](#multiqc): the nf-core default report (software versions, parameters, methods)
- [Pipeline information](#pipeline-information): run time, resources and parameters of the run

### Normalization, mappings and annotation

| Directory | Contents |
|---|---|
| `normalized_gwas/` | `<gwas>_<id>.tsv` (`<gwas>` = file name, `<id>` = hash of the full path): GWAS with the columns `SNP`, `P`, matched to the reference panel; `SNP` is the panel's own id (`CHR:POS:REF:ALT` in the EUR panel) |
| `gene_annotation/` | `gene_annotation.tsv` (gene, chr, start, end, strand, symbol; autosomes), `gene_exons.tsv`, `gene_types.tsv` |
| `pos/`, `eqtl/`, `hic/` | `<strategy>_<id>.pkl`: SNP-to-gene assignment per mapping, plus a `*_manifest.csv` with its parameters. `hic/` also contains `hic_<id>.regions.tsv` (linked regions for the report; only with `--report_snp_lists`) |
| `tom/` | `tom_<id>.signifgenepairs.txt` (co-expressed pairs with TOM ≥ threshold), `tom_<id>.sft.tsv` (scale-free fit per power, for choosing `tom_beta`), `tommap_<id>.pkl`, `tom_manifest.csv` |
| `merge/` | `merge_<id>.annot`: the union of all mappings of a row in MAGMA `.annot` format; this is the input of every gene-scoring method. `merged_mappings_manifest.csv` lists the parameters |

### Gene scores

Every method writes the same columns as MAGMA's `.genes.out` (`GENE CHR START STOP NSNPS NPARAM N ZSTAT P`). Methods are therefore interchangeable downstream. Which genes each method scores is explained in [scoring_methods.md](scoring_methods.md#which-genes-each-method-scores).

| Directory | Contents |
|---|---|
| `magma/` | `magma_<id>.genes.out` and `magma_analyses_manifest.csv`. One row per analysis, with trait, GWAS, N, mapping id and mapping parameters; this is the key to all ids |
| `mean_snp_pvalue/` | `baseline-<method>_<id>.genes.out` for each method of `--baseline_methods` (`meanchi2`, `fisher`, `minp`, `meanp`; same `<id>` as the MAGMA analysis). No LD correction, for comparison only ([scoring_methods.md](scoring_methods.md)) |
| `pascalx/` | `pascalx_<id>.genes.out` (same `<id>` as the MAGMA analysis); `pascalx_<id>.trans_snps.tsv` (`GENE`, `NSNPS_MAPPED`, `NSNPS_TRANS`) for genes whose mapped SNPs include SNPs on another chromosome, which PascalX leaves out ([scoring_methods.md](scoring_methods.md#pascalx-scores-cis-snps-only-code-review-c2-2026-11-16)) |
| `mbat_combo/` | `mbat_<id>.gene.assoc.mbat` (MBAT_COMBO: all three p-values P_fastBAT, P_mBAT, P_mBATcombo with Chisq_fastBAT, Chisq_mBAT, No.SNPs, No.Eigenvalues, TopSNP; whenever one of the three tools is on) `mbat_<id>.gene_status.tsv` (every gene that was not scored, with `Status` skipped / failed and the reason) and `mbat_<id>.genes.out` (MBAT_TO_GENESOUT, P = P_mBATcombo, only with `--run_mbat_combo`). The `.ma` of PREPARE_MA is not published |
| `fastbat/` | `fastbat_<id>.genes.out` (P = P_fastBAT, with `--run_fastbat`) |
| `mbat/` | `mbat-only_<id>.genes.out` (P = P_mBAT, with `--run_mbat`) |
| `build_pascalx/`, `pascalx_refpanel/` | The PascalX build that was created and the converted reference panel. Pass the panel with `--pascalx_refpanel_dir` to reuse it |

Meta rows (several GWAS) get their results from GENE_META (`magma --meta` over the per-GWAS results of the method), in the directory of the method, next to the single-GWAS results (baselines in `mean_snp_pvalue/`).

`NSNPS` / `NPARAM` do not mean the same in every method ([scoring_methods.md](scoring_methods.md#which-genes-each-method-scores)); compare methods on `ZSTAT` / `P`.

### Interactive report data

<details markdown="1">
<summary>Output files</summary>

- `report_data/`
  - `runs.parquet`: one row per scoring run (method × GWAS × mapping) with its parameters, tissue, tissue group, headline statistics (genes scored, Bonferroni hits, minimum p, λ GC) and `sheet_row`, the samplesheet row of the run (the report's "Samplesheet" order; from `report_order.csv`, which the pipeline passes only to BUILD_REPORT_DATA).
  - `gene_scores.parquet`: every gene score of every run (gene, number of SNPs, Z, p).
  - `genes.parquet`: gene symbols and positions.
  - `mapping_stats.parquet`, `mapping_genes.parquet`: genes, SNPs and SNPs per gene for each mapping (`mapping_stats` also has `sheet_row`: the first samplesheet row using the mapping).
  - `mapping_overlap.parquet`: pairwise gene and SNP Jaccard overlap between mappings.
  - `gene_snps.parquet`: every gene–SNP pair, with the mapping source(s) that linked it (positional, eQTL, Hi-C, TOM); only with `--report_snp_lists`.
  - `snp_pvalues.parquet`: the GWAS p-value of every mapped SNP, per trait; only with `--report_snp_lists`.
  - `snp_positions.parquet`: chromosome and position of the mapped SNPs whose id holds no position (e.g. rsIDs; from `--bim_file`), so the locus plot can place them; only with `--report_snp_lists` and only when such SNPs exist.
  - `hic_regions.parquet`: the Hi-C regions each gene is linked to, per Hi-C mapping (the regulatory elements in the gene lookup's track plot); only with `--report_snp_lists`.
  - `meta.json`: bundle schema version, pipeline version and creation date.

</details>

Open it with `streamlit run report_app/app.py -- --data <outdir>/report_data` (see the
usage docs), or zip the folder and upload it in the app.



### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: one report with the software versions, the workflow parameters and the methods description.
  - `multiqc_data/`, `multiqc_plots/`.

</details>

[MultiQC](http://multiqc.info) writes the nf-core default report for traceability. Since 2026-11-16 the pipeline no longer writes its own MultiQC comparison reports (mapping overview, by_tool, by_mapping); mappings and methods are compared in the Streamlit report.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
