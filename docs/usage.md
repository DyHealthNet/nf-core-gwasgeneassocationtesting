# nf-core/gwasgeneassociationtesting: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/gwasgeneassociationtesting/usage](https://nf-co.re/gwasgeneassociationtesting/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Samplesheet input

You will need to create a samplesheet describing each GWAS and the SNP-to-gene mapping
strategies to run on it. Specify its location with:

```bash
--input '[path to samplesheet file]'
```

Each **row** is one (GWAS × mapping-strategy) combination. The same GWAS may appear on
several rows with different mapping columns filled in — that is how mapping strategies
are compared. Rows sharing the same mapping parameters are deduplicated internally, so
an expensive mapping is computed once and reused.

A mapping strategy is enabled simply by filling in its columns and skipped by leaving
them empty. Only `gwas_phenocode`, `gwas_file` and `num_samples` are required.

```csv title="samplesheet.csv"
gwas_phenocode,gwas_file,num_samples,pos_window_up,pos_window_down,eqtl_tissue_file,tom_expression_file,tom_beta
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.signif_variant_gene_pairs.txt.gz,,
atrial_fibrillation,/data/afib.tbl,1030836,10000,10000,/data/Brain.signif_variant_gene_pairs.txt.gz,/data/GTEx_v8_Cortex_Expression.txt,24
```

| Column | Required | Description |
| --- | --- | --- |
| `gwas_phenocode` | yes | Trait label; identifies the GWAS across rows and reports. |
| `gwas_label` | no | Name of the GWAS in the interactive report; rows of one GWAS should share it. Defaults to the GWAS file name. |
| `gwas_file` | yes | Path to the GWAS summary statistics file, or a list of files for a meta-analysis (see below). |
| `num_samples` | yes | GWAS sample size, passed to the gene-scoring tools; one per file for a list. |
| `pos_window_up` / `pos_window_down` | no | Enables **positional** mapping: bp window up/downstream of the gene. |
| `eqtl_tissue_file` | no | Enables **eQTL** mapping: tissue eQTL file (e.g. GTEx `signif_variant_gene_pairs`). GTEx v8 files (hg38) need `--gtex_lookup_table`, which translates their variants to hg19. |
| `eqtl_pval_thresh` / `eqtl_tss_thresh` | no | Optional eQTL filters (p-value, distance to TSS). |
| `hic_path` | no | Enables **Hi-C** mapping: `.bedpe` of chromatin interactions. |
| `hic_max_interaction_distance`, `min_hic_score`, `hic_promoter_upstream`, `hic_promoter_downstream`, `hic_resolution` | no | Optional Hi-C parameters. |
| `hic_anchor` | no | Gene regions the other Hi-C anchor must overlap to link a SNP to a gene: `promoter` (default, 2 kb upstream of each TSS), `exon`, or `both` (as in H-MAGMA). Empty rows use `--hic_anchor` (default `promoter`), so the column is only needed to mix anchor types: rows that differ only here are separate mappings, so one run can compare them; see `assets/samplesheet_hic_anchor.csv`. Names tag the anchor (`Liver+exon`, `Liver exon-only`) only when it differs between runs. |
| `tom_expression_file` | no | Enables the **TOM / nMAGMA co-expression** mapping: a genes × samples expression matrix of the tissue, with all genes (the pipeline keeps the top 20% most variable genes itself). Requires `eqtl_tissue_file` on the same row. |
| `tom_pairs_file` | no | Ready-made co-expression network instead of `tom_expression_file`: a gene-pair list (`gene1_name`, `gene2_name`, `tom_val`), e.g. nMAGMA's published `*_signifgenepairs.txt`. The TOM calculation is skipped and the pairs are used as given. |
| `tom_threshold` | no | Minimum topological overlap for a co-expressed pair (default `--tom_threshold`, 0.15). |
| `tom_beta` | no | WGCNA soft-thresholding power; chosen automatically when empty. |

GWAS and eQTL variants are matched to the reference panel (`--bim_file`) on chromosome,
position and allele pair, so the allele order of the input files does not matter. The
NORMALIZE and EQTL_MAPPING logs report how many variants matched as-is, after swapping
the alleles, after a strand flip, or not at all.

### Meta-analysis of several GWAS

A row can list several GWAS files, with one sample size per file in the same order:

```csv title="samplesheet.csv"
gwas_phenocode,gwas_label,gwas_file,num_samples,pos_window_up,pos_window_down
PGC_meta_Positional,PGC1+PGC2,"[/data/pgc1.txt.gz,/data/pgc2.gz]","[32143,82315]",0,0
```

The brackets need quotes in a CSV; `/data/pgc1.txt.gz;/data/pgc2.gz` and `32143;82315`
work without them. Each GWAS is scored on the row's mapping by every enabled method, and
the results are combined per method with `magma --meta genes=`: per gene, a
sample-size-weighted Z (`sum sqrt(N_i) Z_i / sqrt(sum N_i)`, with `Z_i` from the gene's
p-value). MAGMA must be available even when another scoring method is selected.
MAGMA requires positive `NSNPS` and `NPARAM`; zero placeholders in the input are
replaced by 1 in temporary copies, so these counts in the meta-analysis output
can include placeholder values and must not be interpreted as measured counts.
The source results are unchanged. The row appears
in all reports as one GWAS (`gwas_label`, by default the file names joined with `+`).
When a single-GWAS row already scores the same file with the same sample size and
mapping, its result is reused.

See [SNP-to-gene mappings and gene-scoring methods](mapping_strategies_and_scoring.md)
for what each strategy does, how to select gene-scoring methods (including running
several baselines at once), and how to switch PascalX between its native window mode
and the pipeline's mapping mode.

## Interactive report

Besides the MultiQC reports, the pipeline writes `<outdir>/report_data/`, a compact
Parquet bundle that the Streamlit app in `report_app/` opens. The app compares runs
across tissues, mappings, methods and GWAS (UpSet plots, overlap and correlation
heatmaps, Z-score scatter, top-k agreement), shows gene-level Manhattan and QQ plots, and
looks up single genes across every run.

Install the app's dependencies once (`pip install -r report_app/requirements.txt`, or use a
conda env with the same packages). Then start it on a compute node and open it through an
SSH tunnel:

```bash
srun --partition=exbio-cpu --cpus-per-task=2 --mem=8G --pty \
    streamlit run report_app/app.py --server.port 8501 -- --data results/report_data
# on your laptop, then open http://localhost:8501
ssh -L 8501:<compute-node>:8501 <user>@<login-host>
```

The sidebar switch *Protein-coding genes only* restricts every page to protein-coding
genes (as the nMAGMA paper does): gene p-values stay the same, while the Bonferroni
threshold and all per-run statistics are recomputed over the coding genes.

The app finds its data from `--data <report_data folder>` or `--data-zip <data.zip>`,
the `GWAS_REPORT_DATA` environment variable,
`st.secrets["data_dir"]`, or a `report_data/` folder in the working directory. It also
accepts an uploaded `.zip` of `report_data/`, so you can host it (e.g. on Streamlit
Community Cloud with `report_app/app.py` as the entry point) without putting data in the
repository.

| Parameter | Default | Description |
| --- | --- | --- |
| `--skip_streamlit_report` | `false` | Do not build `report_data/`. |
| `--report_snp_lists` | `false` | Also store every gene–SNP pair, which shows SNP lists in the gene lookup. Adds several hundred MB. |
| `--report_tissue_map` | `assets/report_tissue_map.yml` | YAML that groups tissue names from eQTL and Hi-C sources (e.g. `Brain_Cortex` and `Dorsolateral_Prefrontal_Cortex` → `Cortex`). |

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/gwasgeneassociationtesting --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/gwasgeneassociationtesting -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/gwasgeneassociationtesting
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/gwasgeneassociationtesting releases page](https://github.com/nf-core/gwasgeneassociationtesting/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
