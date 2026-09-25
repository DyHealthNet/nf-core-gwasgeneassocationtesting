import csv

header = [
    "gwas_phenocode", "gwas_label", "gwas_file", "num_samples",
    "pos_window_up", "pos_window_down", 
    "eqtl_tissue_file", "eqtl_pval_thresh", "eqtl_tss_thresh",
    "hic_path", "tom_expression_file"
]

# Paths
gwas_pgc1 = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples/PGC1_Sweden.txt.gz"
gwas_pgc1 = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples/scz.swe.pgc1.results.v3.txt.gz"
gwas_pgc2 = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples/clozuk_pgc2.meta.sumstats.txt"

# eqtl paths — GTEx v7 is hg19 like the EUR reference panel; v8 is hg38 and matches no SNPs
eqtl_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GTex/GTEx_Analysis_v7_eQTL"
eqtl_tissues = {
    "Cortex": f"{eqtl_base}/Brain_Cortex.v7.signif_variant_gene_pairs.txt.gz",
    "Hippocampus": f"{eqtl_base}/Brain_Hippocampus.v7.signif_variant_gene_pairs.txt.gz",
    "Liver": f"{eqtl_base}/Liver.v7.signif_variant_gene_pairs.txt.gz",
    "SmallBowel": f"{eqtl_base}/Small_Intestine_Terminal_Ileum.v7.signif_variant_gene_pairs.txt.gz"
}

# hic paths
hic_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/HIC/3DIV_hg38"
# hic paths (hg19)
hic_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/HIC/3DIV_hg19"
hic_tissues = {
    "Cortex": f"{hic_base}/DPC.bedpe",
    "Cortex": f"{hic_base}/Dorsolateral_Prefrontal_Cortex.bedpe",
    "Hippocampus": f"{hic_base}/Hippocampus.bedpe",
    "Liver": f"{hic_base}/Liver.bedpe",
    "SmallBowel": f"{hic_base}/Small_Bowel.bedpe"
}

# GTEx v8 expression per tissue for the TOM (all genes; CALCULATE_TOM applies the top-20% variance filter itself)
tom_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GTex/GTEx_v8_expression"
tom_tissues = {
    "Cortex": f"{tom_base}/GTEx_v8_Cortex_Expression.txt.gz",
    "Hippocampus": f"{tom_base}/GTEx_v8_Hippocampus_Expression.txt.gz",
    "Liver": f"{tom_base}/GTEx_v8_Liver_Expression.txt.gz",
    "SmallBowel": f"{tom_base}/GTEx_v8_Small_Bowel_Expression.txt.gz"
}

N_pgc1 = 150000  # Placeholder sample size
N_pgc2 = 105318  # CLOZUK+PGC2 sample size

rows = []

for gwas_name, gwas_path, n in [("PGC1_Sweden", gwas_pgc1, N_pgc1), ("PGC2", gwas_pgc2, N_pgc2)]:
    # 1. Positional (e.g. 10kb window)
    rows.append([
        f"{gwas_name}_Positional", gwas_name, gwas_path, n,
        10000, 10000,
        "", "", "", "", ""
    ])

    # For each tissue, add eQTL, Hi-C, and TOM
    for tissue in eqtl_tissues.keys():
        eqtl_file = eqtl_tissues[tissue]
        hic_file = hic_tissues[tissue]
        tom_expr = tom_tissues[tissue]
        
        # 2. eQTL mapping
        rows.append([
            f"{gwas_name}_eQTL_{tissue}", gwas_name, gwas_path, n,
            "", "",
            eqtl_file, "0.05", "",
            "", ""
        ])
        
        # 3. Hi-C mapping
        rows.append([
            f"{gwas_name}_HiC_{tissue}", gwas_name, gwas_path, n,
            "", "",
            "", "", "",
            hic_file, ""
        ])
        
        # 4. TOM mapping (requires both eqtl and tom expression)
        rows.append([
            f"{gwas_name}_TOM_{tissue}", gwas_name, gwas_path, n,
            "", "",
            eqtl_file, "0.05", "",
            "", tom_expr
        ])

        # 5. nMAGMA: eQTL + Hi-C + TOM in one annotation, as in the paper
        rows.append([
            f"{gwas_name}_nMAGMA_{tissue}", gwas_name, gwas_path, n,
            "", "",
            eqtl_file, "0.05", "",
            hic_file, tom_expr
        ])

with open("/nfs/home/students/l.sima/code/nf-core-gwasgeneassociationtesting/samplesheet.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(header)
    writer.writerows(rows)

print("Created samplesheet.csv")
