# PascalX & mBAT-combo: process flowchart

```mermaid
flowchart TD
    %% ── Inputs ───────────────────────────────────────────────────────────────
    RAW["Raw GWAS file\n(beta · SE · freq · p)"]
    BFILE["PLINK bfiles\n(1000G EUR)"]
    GTF["GENCODE GTF"]

    %% ── Shared upstream ──────────────────────────────────────────────────────
    subgraph UPSTREAM["Shared upstream"]
        direction TB
        NRM["NORMALIZE\nnormalize_GWAS.py"]
        NORM_OUT[/"normalized GWAS\nSNP: CHR:POS:REF:ALT · P"/]
        MAP["Mapping modules\nPOSITIONAL / EQTL / HIC"]
        PICKLES[/"per-strategy .pkl files"/]
        MERGE["MERGE\nmerge.py"]
        ANNOT[/"pipeline .annot file\ngene → SNP sets"/]
        PGA["PREPARE_GENE_ANNOTATION\ngene_annotation_from_gtf.py"]
        GENE_TSV[/"gene_annotation.tsv\ngene_id · chr · start · end · strand · symbol"/]

        NRM --> NORM_OUT
        MAP --> PICKLES --> MERGE --> ANNOT
        GTF --> PGA --> GENE_TSV
    end

    RAW --> NRM
    RAW --> MAP
    RAW -->|"raw GWAS\n(kept for mBAT)"| MBAT_MA

    %% ── PascalX branch ───────────────────────────────────────────────────────
    subgraph PASCALX_BRANCH["PascalX branch"]
        direction TB

        subgraph BUILD_PANEL["BUILD_PASCALX_REFPANEL\n(once; skipped if cached)"]
            direction TB
            RECODE["plink --recode12 transpose\nchr 1–22 → EUR.chrN.tped.gz"]
            BUILD_PY["pascalx_build_refpanel.py\nPascalX.refpanel.set_refpanel()"]
            PANEL[/"pascalx_refpanel/\nEUR.chrN.db + EUR.chrN.idx.gz"/]
            RECODE --> BUILD_PY --> PANEL
        end

        subgraph PX_SCORE["PASCALX process\npascalx_score.py"]
            direction TB
            PX_LOAD_REF["load_refpanel()\nmemory-map .db files (chr 1–22)"]
            PX_LOAD_GENOME["load_genome()\ngene positions from annotation TSV"]
            PX_LOAD_GWAS["load_GWAS()\nnormalized SNP→P"]

            PX_MODE{{"pascalx_use_mapping?"}}

            PX_WIN["internal positional window\n± pascalx_window bp (default 50 kb)"]
            PX_MAP["annot_to_mapping()\n.annot → gene↔snp flat pairs\nload_mapping() overrides window"]

            PX_SCORE_ALL["score_all()\nchi-squared mixture\neigenvalue-weighted LD\n(MAF ≥ pascalx_maf · var ≤ pascalx_varcutoff)"]
            PX_OUT[/"*.genes.out\nGENE CHR START STOP NSNPS NPARAM N ZSTAT P"/]

            PX_LOAD_REF --> PX_LOAD_GENOME --> PX_LOAD_GWAS --> PX_MODE
            PX_MODE -->|"false\none run per trait"| PX_WIN
            PX_MODE -->|"true\none run per trait × mapping"| PX_MAP
            PX_WIN --> PX_SCORE_ALL
            PX_MAP --> PX_SCORE_ALL
            PX_SCORE_ALL --> PX_OUT
        end

        BFILE --> BUILD_PANEL
        PANEL --> PX_LOAD_REF
    end

    NORM_OUT --> PX_LOAD_GWAS
    ANNOT -->|"mapping mode only"| PX_MAP
    GENE_TSV --> PX_LOAD_GENOME

    %% ── mBAT-combo branch ────────────────────────────────────────────────────
    subgraph MBAT_BRANCH["mBAT-combo branch  (MBAT_COMBO process)"]
        direction TB

        MBAT_MA["prepare_ma.py\nraw GWAS → GCTA COJO .ma\nSNP A1 A2 freq b se p N"]

        MBAT_MODE{{"mbat_use_mapping?"}}

        %% positional sub-path
        subgraph MBAT_POS["positional mode"]
            direction TB
            GENE_LIST["build gene_list.txt\nfrom gene_annotation.tsv\nchr · start · end · gene_id"]
            GCTA_NAT["gcta64 --mBAT-combo\n--mBAT-gene-list\n--mBAT-wind (default 50 kb)"]
            MBAT_RAW_OUT[/"<id>.gene.assoc.mbat"/]
            GENE_LIST --> GCTA_NAT --> MBAT_RAW_OUT
        end

        %% mapping sub-path
        subgraph MBAT_MAP["mapping mode"]
            direction TB
            SETLIST["annot_to_gcta_setlist.py\n.annot → GCTA set-list format\nsplit into chunks ≤ mbat_fastbat_max_snps unique SNPs"]
            GCTA_FAST["gcta64 --fastBAT\nper chunk (≤ ~12K matched SNPs → LD ~1 GB)\n→ chunk_NN.fastbat"]
            CAT_CHUNKS["cat chunks\n→ <id>.fastbat\n(P_fastBAT per gene)"]

            subgraph R_LOOP["mbat_combo_fork.R  (per gene)"]
                direction TB
                INTERSECT["intersect gene SNPs\nGWAS .ma ∩ reference BIM"]
                BEDMAT["BEDMatrix\nload genotypes for matched SNPs"]
                FLIP["allele_flip_gwas_beta()\nalign alleles · flip beta · drop freq-mismatch > 0.2"]
                LD["R = cor(genotype_matrix)\nper-gene LD matrix"]
                EIGEN["eigen(R)\neigendecomposition"]
                PMBAT["mbat_SVD()\ntop eigenvectors (mbat_prop % variance)\nquadratic form χ² → P_mBAT"]
                ACAT["ACATO(P_fastBAT, P_mBAT)\nCauchy combination → P_mBATcombo"]
                INTERSECT --> BEDMAT --> FLIP --> LD --> EIGEN --> PMBAT --> ACAT
            end

            SETLIST --> GCTA_FAST --> CAT_CHUNKS --> R_LOOP
            CAT_CHUNKS -->|"P_fastBAT lookup"| PMBAT
        end

        CONV["mbat_to_genesout.py\nP_mBATcombo → ZSTAT · join gene positions\n→ shared output format"]
        MBAT_OUT[/"*.genes.out\nGENE CHR START STOP NSNPS NPARAM N ZSTAT P"/]

        MBAT_MA --> MBAT_MODE
        MBAT_MODE -->|"false\none run per trait"| MBAT_POS
        MBAT_MODE -->|"true\none run per trait × mapping"| MBAT_MAP
        MBAT_POS --> CONV
        MBAT_MAP --> CONV
        CONV --> MBAT_OUT
    end

    RAW --> MBAT_MA
    ANNOT -->|"mapping mode only"| SETLIST
    GENE_TSV --> GENE_LIST
    GENE_TSV --> CONV
    BFILE -->|"BED for BEDMatrix"| BEDMAT
    BFILE -->|"--bfile for fastBAT"| GCTA_FAST
    BFILE -->|"--bfile for mBAT-combo"| GCTA_NAT

    %% ── Shared output ────────────────────────────────────────────────────────
    subgraph OUTPUT["Shared output"]
        SCORES["ch_gene_scores"]
        SUMMARIZE["SUMMARIZE_GENE_SCORES"]
        SCORES --> SUMMARIZE
    end

    PX_OUT --> SCORES
    MBAT_OUT --> SCORES
```

## Notes

- **PascalX** consumes the *normalized* GWAS (SNP id + P only); **mBAT-combo** always reads the *raw* GWAS because P_mBAT requires beta and SE.
- `BUILD_PASCALX_REFPANEL` runs at most once per pipeline invocation; its output directory can be cached via `params.pascalx_refpanel_dir`.
- The fastBAT chunking in mapping mode is purely a memory-management step — each chunk is an independent GCTA call, results are concatenated before the R script runs.
- Both processes emit the shared `GENE CHR START STOP NSNPS NPARAM N ZSTAT P` column format so `SUMMARIZE_GENE_SCORES` and all downstream tools are agnostic to which scorer produced the file.
