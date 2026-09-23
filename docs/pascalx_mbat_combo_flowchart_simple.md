# Gene-scoring methods — simplified flowchart

```mermaid
flowchart TD
    %% ── Shared inputs ────────────────────────────────────────────────────────
    RAW(["Raw GWAS\nbeta · SE · freq · p"])
    REF(["1000G EUR\nPLINK bfiles"])
    GTF(["GENCODE GTF"])

    NRM["NORMALIZE"]
    NORM_OUT[/"Normalized GWAS\nSNP · P"/]
    MAP["SNP → gene mapping\npositional / eQTL / Hi-C"]
    ANNOT[/"Pipeline .annot\ngene → SNP sets"/]
    GENES[/"Gene annotation\nTSV"/]

    RAW --> NRM --> NORM_OUT
    RAW --> MAP --> ANNOT
    GTF --> GENES

    %% ── Four scoring method branches ────────────────────────────────────────
    subgraph MG["MAGMA"]
        direction TB
        MG1["magma --gene-analysis\n(licensed binary, no container)"]
        MG_OUT[/"*.genes.out"/]
        MG1 --> MG_OUT
    end

    subgraph BL["Mean-SNP-p-value\n(baseline)"]
        direction TB
        BL1["mean_snp_pvalue.py\nmean p-value of SNPs per gene"]
        BL_OUT[/"*.genes.out"/]
        BL1 --> BL_OUT
    end

    subgraph PX["PascalX"]
        direction TB
        PX1["Build reference panel\n1000G EUR → binary .db files\n(once, cached)"]
        PX2{{"positional\nor mapping?"}}
        PX3["Internal ±50 kb window\naround each gene"]
        PX4["Use pipeline .annot\n(eQTL + Hi-C SNPs included)"]
        PX5["chi-squared mixture\nLD-eigenvalue weighted\n→ gene p-value"]
        PX_OUT[/"*.genes.out"/]

        PX1 --> PX2
        PX2 -->|"default"| PX3
        PX2 -->|"pascalx_use_mapping"| PX4
        PX3 & PX4 --> PX5 --> PX_OUT
    end

    subgraph MB["mBAT-combo"]
        direction TB
        MB1["Build COJO .ma file\n(needs beta, SE, freq)"]
        MB2{{"positional\nor mapping?"}}
        MB3["GCTA --mBAT-combo\ncoordinate window"]
        MB4["GCTA --fastBAT\n(chunked by SNP count)\n+ per-gene LD → P_mBAT\nACATCombine → P_mBATcombo"]
        MB_OUT[/"*.genes.out"/]

        MB1 --> MB2
        MB2 -->|"default"| MB3
        MB2 -->|"mbat_use_mapping"| MB4
        MB3 & MB4 --> MB_OUT
    end

    %% ── Feed branches ────────────────────────────────────────────────────────
    NORM_OUT --> MG1
    ANNOT --> MG1
    REF --> MG1

    NORM_OUT --> BL1
    ANNOT --> BL1

    REF --> PX1
    NORM_OUT --> PX2
    ANNOT -->|"mapping mode"| PX4

    RAW --> MB1
    REF --> MB3 & MB4
    ANNOT -->|"mapping mode"| MB4
    GENES --> MB3 & MB4

    %% ── Shared output ────────────────────────────────────────────────────────
    MG_OUT & BL_OUT & PX_OUT & MB_OUT --> SUM["SUMMARIZE_GENE_SCORES\ngene · ZSTAT · P"]
```

| | MAGMA | Baseline | PascalX | mBAT-combo |
|---|---|---|---|---|
| **GWAS input** | Normalized (SNP + P) | Normalized (SNP + P) | Normalized (SNP + P) | Raw (needs beta, SE, freq) |
| **Reference panel** | PLINK .bed | — | PascalX binary .db | PLINK .bed |
| **SNP→gene** | Pipeline .annot | Pipeline .annot | Internal ±50 kb window (or .annot) | Coordinate window (or .annot) |
| **Statistical test** | SNP chi-sq burden (MAGMA) | Mean SNP p-value | chi-squared mixture (LD eigenvalues) | ACAT(P_fastBAT, P_mBAT) |
| **Effect sizes used** | No | No | No | Yes |
