import csv

header = [
    "gwas_phenocode", "gwas_label", "gwas_file", "num_samples",
    "pos_window_up", "pos_window_down",
    "eqtl_tissue_file", "eqtl_pval_thresh", "eqtl_tss_thresh",
    "hic_path", "tom_expression_file", "tom_pairs_file"
]

# GWAS of the nMAGMA paper (Yang et al. 2020), see GWAS_examples/README
gwas_dir = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples"
gwas_pgc1 = f"{gwas_dir}/scz.swe.pgc1.results.v3.txt.gz"   # dataset1: PGC1 + Sweden (scz2013sweden)
gwas_pgc2 = f"{gwas_dir}/daner_PGC_SCZ52_0513a.hq2.gz"     # dataset2: PGC2 (scz2014)
# gwas_pgc2 = f"{gwas_dir}/clozuk_pgc2.meta.sumstats.txt"  # alternative: CLOZUK+PGC2 2018, N = 105318

N_pgc1 = 32143   # 13,833 cases + 18,310 controls
N_pgc2 = 82315   # 35,476 cases + 46,839 controls

# (name, label, [files], [sample sizes]); a row with several files is scored per GWAS and
# meta-analysed like `magma --meta` (the paper's reported results are this meta-analysis)
gwas_sets = [
    ("PGC1_Sweden", "PGC1_Sweden", [gwas_pgc1], [N_pgc1]),
    ("PGC2", "PGC2", [gwas_pgc2], [N_pgc2]),
    ("PGC_meta", "PGC1_Sweden+PGC2", [gwas_pgc1, gwas_pgc2], [N_pgc1, N_pgc2]),
]

# eQTL: GTEx v8 like the paper (hg38 -> hg19 via params.gtex_lookup_table); v7 is hg19 already
eqtl_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GTex/GTEx_Analysis_v8_eQTL"
eqtl_tissues = {
    "Cortex": f"{eqtl_base}/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz",
    "Hippocampus": f"{eqtl_base}/Brain_Hippocampus.v8.signif_variant_gene_pairs.txt.gz",
    "Liver": f"{eqtl_base}/Liver.v8.signif_variant_gene_pairs.txt.gz",
    "SmallBowel": f"{eqtl_base}/Small_Intestine_Terminal_Ileum.v8.signif_variant_gene_pairs.txt.gz"
}
# eqtl_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GTex/GTEx_Analysis_v7_eQTL"
# eqtl_tissues = {t: f.replace("v8", "v7") for t, f in eqtl_tissues.items()}

# hic paths (hg19)
hic_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/HIC/3DIV_hg19"
hic_tissues = {
    "Cortex": f"{hic_base}/Dorsolateral_Prefrontal_Cortex.bedpe",
    "Hippocampus": f"{hic_base}/Hippocampus.bedpe",
    "Liver": f"{hic_base}/Liver.bedpe",
    "SmallBowel": f"{hic_base}/Small_Bowel.bedpe"
}

# GTEx v8 expression per tissue for the TOM (all genes; SNP2GENE_TOM_NETWORK applies the top-20% variance filter itself)
tom_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/GTex/GTEx_v8_expression"
tom_tissues = {
    "Cortex": f"{tom_base}/GTEx_v8_Cortex_Expression.txt.gz",
    "Hippocampus": f"{tom_base}/GTEx_v8_Hippocampus_Expression.txt.gz",
    "Liver": f"{tom_base}/GTEx_v8_Liver_Expression.txt.gz",
    "SmallBowel": f"{tom_base}/GTEx_v8_Small_Bowel_Expression.txt.gz"
}

# The paper's published co-expression networks (nMAGMA Signifgenepairs.zip): they cannot be
# recomputed from GTEx v8 with the published script (see nMAGMA_TOM/README)
tom_pairs_base = "/nfs/data/DyHealthNet/gwasgeneassociationtesting/nMAGMA_TOM"
tom_pairs = {
    "Cortex": f"{tom_pairs_base}/nMAGMA_Cortex_signifgenepairs.txt",
    "Hippocampus": f"{tom_pairs_base}/nMAGMA_Hippocampus_signifgenepairs.txt",
    "Liver": f"{tom_pairs_base}/nMAGMA_Liver_signifgenepairs.txt",
    "SmallBowel": f"{tom_pairs_base}/nMAGMA_Small_Bowel_signifgenepairs.txt"
}
# True: use the paper's networks; False: compute them from tom_tissues (needs tom_beta where no
# soft-thresholding power fits)
USE_PAPER_TOM = True

# eQTL p-value filter (pval_beta); empty = none, as in the paper
EQTL_PVAL = ""

# Every mapping includes the paper's physical-location annotation: SNPs inside the gene body (0 kb window)
POS = 0


def cell(values):
    """One value, or a list for a multi-GWAS row."""
    return values[0] if len(values) == 1 else "[" + ",".join(str(v) for v in values) + "]"


rows = []

for gwas_name, label, files, ns in gwas_sets:
    g = [label, cell(files), cell(ns)]

    # 1. MAGMA: positional only (0 kb, as in the paper), plus a 10 kb window for comparison
    rows.append([f"{gwas_name}_Positional", *g, POS, POS, "", "", "", "", "", ""])
    rows.append([f"{gwas_name}_Positional10kb", *g, 10000, 10000, "", "", "", "", "", ""])

    # For each tissue, the paper's combinations, each on top of the positional annotation
    for tissue in eqtl_tissues.keys():
        eqtl_file = eqtl_tissues[tissue]
        hic_file = hic_tissues[tissue]
        # (tom_expression_file, tom_pairs_file)
        tom = ["", tom_pairs[tissue]] if USE_PAPER_TOM else [tom_tissues[tissue], ""]

        # 2. MAGMA + eQTL
        rows.append([f"{gwas_name}_eQTL_{tissue}", *g, POS, POS, eqtl_file, EQTL_PVAL, "", "", "", ""])

        # 3. MAGMA + Hi-C
        rows.append([f"{gwas_name}_HiC_{tissue}", *g, POS, POS, "", "", "", hic_file, "", ""])

        # 4. MAGMA + Hi-C + eQTL
        rows.append([f"{gwas_name}_HiC_eQTL_{tissue}", *g, POS, POS, eqtl_file, EQTL_PVAL, "", hic_file, "", ""])

        # 5. MAGMA + eQTL + TOM (TOM requires eQTL)
        rows.append([f"{gwas_name}_TOM_{tissue}", *g, POS, POS, eqtl_file, EQTL_PVAL, "", "", *tom])

        # 6. nMAGMA: MAGMA + eQTL + Hi-C + TOM
        rows.append([f"{gwas_name}_nMAGMA_{tissue}", *g, POS, POS, eqtl_file, EQTL_PVAL, "", hic_file, *tom])

with open("/nfs/home/students/l.sima/code/nf-core-gwasgeneassociationtesting/samplesheet.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(header)
    writer.writerows(rows)

print(f"Created samplesheet.csv with {len(rows)} rows")
