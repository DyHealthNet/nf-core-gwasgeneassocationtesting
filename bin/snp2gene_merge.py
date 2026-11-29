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
        "--genes",
        type=Path,
        default=None,
        help="Optional gene list (Ensembl IDs, one per line, version suffix ignored); "
             "only these genes are written to the annotation."
    )

    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Full output file path for the merged annotation file."
    )

    return parser.parse_args()


def read_gene_list(path):
    """Ensembl gene IDs (first column, '#' lines and blanks skipped), without version"""
    genes = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                genes.add(line.split()[0].split(".", 1)[0])
    if not genes:
        raise SystemExit(f"ERROR: no gene IDs in {path}")
    return genes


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

    # Optional gene filter: keep only the listed genes
    if args.genes is not None:
        keep = read_gene_list(args.genes)
        unknown = keep - set(gene_positions.index)
        if len(unknown) == len(keep):
            raise SystemExit(f"ERROR: none of the {len(keep)} genes in {args.genes} is in the GTF "
                             f"(Ensembl gene IDs expected)")
        if unknown:
            print(f"WARNING: {len(unknown)} of {len(keep)} listed genes are not in the GTF")
        n_before = len(gene_to_snps)
        gene_to_snps = {g: s for g, s in gene_to_snps.items() if g in keep}
        print(f"Gene filter {args.genes}: {len(gene_to_snps)} of {n_before} mapped genes kept")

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
