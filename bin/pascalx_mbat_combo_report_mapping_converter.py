#!/usr/bin/env python3
"""Build the gene annotation table of PascalX, mBAT-combo and the report from a
GENCODE/Ensembl GTF.

Output is a headerless TSV with one row per gene and the columns:

    gene_id    chr    start    end    strand    symbol

gene_id without version, autosomes only (PascalX and mBAT use only those).
The report's gene types and merged exons come from report_gene_info.py.
"""
import argparse
import re
import pandas as pd

GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
GENE_NAME_RE = re.compile(r'gene_name "([^"]+)"')
AUTOSOMES = {str(c) for c in range(1, 23)}


def parse_args():
    parser = argparse.ArgumentParser(description="Build a gene annotation table from a GTF.")
    parser.add_argument("-g", "--gtf", required=True, help="Path to the GENCODE/Ensembl GTF file.")
    parser.add_argument("-o", "--output", required=True, help="Output TSV path.")
    return parser.parse_args()


def main():
    args = parse_args()

    gtf_cols = ["seqname", "source", "feature", "start", "end",
                "score", "strand", "frame", "attribute"]
    gtf = pd.read_csv(args.gtf, sep="\t", comment="#", names=gtf_cols, dtype=str)

    genes = gtf[gtf["feature"] == "gene"].copy()
    genes["gene_id"] = genes["attribute"].str.extract(GENE_ID_RE)[0].str.split(".", n=1).str[0]
    genes["chr"] = genes["seqname"].str.replace("chr", "", regex=False)
    genes = genes[genes["chr"].isin(AUTOSOMES)]
    genes["symbol"] = genes["attribute"].str.extract(GENE_NAME_RE)[0].fillna(genes["gene_id"])

    out = genes[["gene_id", "chr", "start", "end", "strand", "symbol"]].dropna(subset=["gene_id"])
    # Keep one record per gene (GENCODE genes are unique already, but guard anyway)
    out = out.drop_duplicates(subset=["gene_id"])

    out.to_csv(args.output, sep="\t", header=False, index=False)
    print(f"Wrote {len(out)} autosomal genes to {args.output}")


if __name__ == "__main__":
    main()
