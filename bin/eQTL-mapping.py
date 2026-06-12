#!/usr/bin/env python3
import pandas as pd
from pathlib import Path
import argparse
import pickle

def parse_args():
    parser = argparse.ArgumentParser(
        description="Create SNP-gene annotation fi  le for MAGMA from eQTL data and Ensembl annotation."
    )

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="Path to eQTL file of GTEx. Should have columns 'gene_id' and 'variant_id'."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="Path to output file (will be a .pkl file)."
    )

    parser.add_argument(
        "-p", "--pval",
        type=float,
        required=False,
        help="Filter threshold of 'qval' column to determine significant eQTLs."    
    )

    parser.add_argument(
        "-d", "--distance",
        type=int,
        required=False,
        help="Filter threshold of max distance to TSS in bp to determine relevant eQTLs."    
    )

    parser.add_argument(
        "-c_g", "--col_gene",
        type=int,
        required=True,
        help="Index of column with gene ids in eQTL file."    
    )

    parser.add_argument(
        "-c_v", "--col_variant",
        type=int,
        required=True,
        help="Index of column with variant ids in eQTL file."    
    )

    parser.add_argument(
        "-c_p", "--col_pval",
        type=int,
        required=False,
        help="Index of column with p-value in eQTL file."    
    )

    parser.add_argument(
        "-c_d", "--col_distance",
        type=int,
        required=False,
        help="Index of column with distance to TSS in eQTL file."    
    )

    return parser.parse_args()


def main():
    args = parse_args()

    file_path_snp = Path(args.input)
    output_file = Path(args.output)

    gene_snps = pd.read_csv(file_path_snp, sep="\t", compression="infer")

    cols = [args.col_gene, args.col_variant]

    if args.pval is not None:
        cols.append(args.col_pval)
    if args.distance is not None:
        cols.append(args.col_distance)

    gene_snps = gene_snps.iloc[:, cols]

    names = ["gene_id", "variant_id"]
    if args.pval is not None:
        names.append("pval")
    if args.distance is not None:
        names.append("distance")

    gene_snps.columns = names

    if args.pval is not None:
        gene_snps = gene_snps[gene_snps["pval"] <= args.pval]
    if args.distance is not None:
        gene_snps = gene_snps[gene_snps["distance"] <= args.distance]

    # Clean IDs
    gene_snps["gene_id"] = gene_snps["gene_id"].str.replace(r"\..*$", "", regex=True)
    gene_snps["variant_id"] = gene_snps["variant_id"].str.replace(r"_b37|_b38", "", regex=True).str.replace("_", ":")

    # Group by gene
    gene_to_snps = (
        gene_snps
        .groupby("gene_id", sort=False)["variant_id"]
        .apply(set)
        .to_dict()
    )

    # Save as pickle
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "wb") as f:
        pickle.dump(gene_to_snps, f, protocol=pickle.HIGHEST_PROTOCOL)

    print(f"[INFO] Saved eQTL mapping to {output_file}")

if __name__ == "__main__":
    main()
