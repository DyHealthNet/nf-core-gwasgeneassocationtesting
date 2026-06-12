#!/usr/bin/env python3
import argparse
import pandas as pd
from pathlib import Path
import pickle
from collections import defaultdict

def parse_args():
    parser = argparse.ArgumentParser(
        description="Create a SNP-gene annotation file for MAGMA from multiple eQTL pickle files and a GENCODE GTF."
    )

    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        nargs="+",
        required=True,
        help="One or more picklefiles containing a dictionary mapping gene_id → variant_id list."
    )

    parser.add_argument(
        "-g",
        "--gencode",
        type=Path,
        required=True,
        help="Path to GENCODE GTF file."
    )

    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Full output file path for the merged annotation file."
    )

    return parser.parse_args()


def main():
    args = parse_args()
    
    # Ensure the parent directory of the output file exists
    args.output.parent.mkdir(parents=True, exist_ok=True)

    # Load pickles and merge
    gene_to_snps = defaultdict(set)
    for pkl_file in args.input:
        with open(pkl_file, "rb") as f:
            data = pickle.load(f)
        for gene, snps in data.items():
            gene_to_snps[gene].update(snps)

    # Load GENCODE
    gtf_cols = ["seqname", "source", "feature", "start", "end",
                "score", "strand", "frame", "attribute"]

    gencode = pd.read_csv(args.gencode, sep="\t", comment="#", names=gtf_cols)

    gencode_genes = gencode[gencode["feature"] == "gene"].copy()

    gencode_genes["gene_id"] = (
        gencode_genes["attribute"]
            .str.extract(r'gene_id "([^"]+)"')[0]
            .str.split(".", n=1)
            .str[0]
    )

    gene_positions = pd.Series(
        (
            gencode_genes["seqname"].astype(str).str.replace('chr', '')
            + ":" + gencode_genes["start"].astype(str)
            + ":" + gencode_genes["end"].astype(str)
        ).values,
        index=gencode_genes["gene_id"].astype(str)
    )

    # Write output
    with open(args.output, "w") as out:
        out.write("# window_up = 0\n")
        out.write("# window_down = 0\n")

        dropped_genes = 0

        for gene, variants in gene_to_snps.items():
            pos = gene_positions.get(gene)
            if pos is None:
                dropped_genes += 1
                continue

            row = [gene, pos] + sorted(variants)
            out.write("\t".join(row) + "\n")

        print(f"Dropped {dropped_genes} genes due to missing positions.")
        print(f"Saved to {args.output}")


if __name__ == "__main__":
    main()
