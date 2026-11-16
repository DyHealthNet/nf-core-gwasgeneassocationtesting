#!/usr/bin/env python3
import argparse
import os
import sys
import pickle
import pandas as pd

from snp_matching import clean_chr

# ---------------------------------------------------------------------
# Load SNPs from BIM
# ---------------------------------------------------------------------
def load_snps_from_bim(bim_path):
    if not os.path.exists(bim_path):
        sys.exit(f"BIM file not found: {bim_path}")

    bim = pd.read_csv(
        bim_path,
        sep=r"\s+",
        header=None,
        names=["chr", "bim_id", "cm", "pos", "a1", "a2"],
        dtype={"chr": str, "bim_id": str, "pos": int},
    )
    bim["chr"] = clean_chr(bim["chr"])
    bim["snp_id"] = bim["bim_id"]
    snps = bim[["chr", "pos", "snp_id"]].sort_values(["chr", "pos"]).reset_index(drop=True)

    # Create a MultiIndex for fast lookup by chromosome and position
    snps.set_index(["chr", "pos"], inplace=True)

    return snps

# ---------------------------------------------------------------------
# Load genes from GTF
# ---------------------------------------------------------------------
def load_genes_from_gencode_gtf(gtf_path):
    if not os.path.exists(gtf_path):
        sys.exit(f"GTF file not found: {gtf_path}")

    open_fn = open
    if gtf_path.endswith(".gz"):
        import gzip
        open_fn = gzip.open

    records = []
    with open_fn(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom = fields[0]
            start, end, strand = int(fields[3]), int(fields[4]), fields[6]
            attr = dict(item.strip().split(" ") for item in fields[8].strip(";").split(";") if item)
            gene_id = attr.get("gene_id", "").replace('"','').split(".")[0]
            if gene_id:
                records.append((gene_id, chrom, start, end, strand))

    genes = pd.DataFrame(records, columns=["gene_id", "chr", "start", "end", "strand"])
    # BIM codes, so GTF "X" meets BIM "23"
    genes["chr"] = clean_chr(genes["chr"])
    return genes

# ---------------------------------------------------------------------
# Map SNPs to genes (optimized)
# ---------------------------------------------------------------------
def map_snps_to_genes(snps, genes, pos_up, pos_down):
    mapping = {}

    # Pre-filter SNPs by chromosome for faster lookup
    snps_by_chr = {chrom: snps.xs(chrom, level="chr") for chrom in snps.index.get_level_values("chr").unique()}

    # Iterate over genes and match SNPs within the defined position window
    for _, g in genes.iterrows():
        chrom = g["chr"]
        if chrom not in snps_by_chr:
            continue

        snps_chr = snps_by_chr[chrom]
        if g["strand"] == "+":
            start = max(1, g["start"] - pos_up)
            end = g["end"] + pos_down
        else:
            start = max(1, g["start"] - pos_down)
            end = g["end"] + pos_up

        # Filter SNPs for this gene's position window
        snps_in_region = snps_chr[(snps_chr.index.get_level_values("pos") >= start) & (snps_chr.index.get_level_values("pos") <= end)]
        if not snps_in_region.empty:
            mapping[g["gene_id"]] = set(snps_in_region["snp_id"])

    return mapping

# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Positional SNP-to-gene mapping")
    parser.add_argument("--bim-path", required=True)
    parser.add_argument("--gtf-path", required=True)
    parser.add_argument("--pos-window-up", type=int, required=True)
    parser.add_argument("--pos-window-down", type=int, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    snps = load_snps_from_bim(args.bim_path)
    genes = load_genes_from_gencode_gtf(args.gtf_path)
    mapping = map_snps_to_genes(snps, genes, args.pos_window_up, args.pos_window_down)

    with open(args.output, "wb") as f:
        pickle.dump(mapping, f)

if __name__ == "__main__":
    main()
