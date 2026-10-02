#!/usr/bin/env python3
"""Build a gene annotation table from a GENCODE/Ensembl GTF.

Output is a headerless TSV with one row per gene and the columns:

    gene_id    chr    start    end    strand    symbol

The ``gene_id`` is the Ensembl identifier with the version suffix stripped, so
that it matches the gene identifiers used by the MERGE / MAGMA steps. Only the
autosomes (1-22) are kept, because both PascalX and mBAT-combo operate on the
autosomes. The same file is consumed by PascalX (``load_genome``) and, after a
column re-ordering, by mBAT-combo (``--mBAT-gene-list``).

With ``--types-output`` it also writes ``gene_id  gene_type`` for every gene of
the GTF (all chromosomes), which the report uses to restrict to protein-coding
genes. That is a separate file because PascalX and mBAT read the annotation by
column position.
"""
import argparse
import re
import pandas as pd

GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
GENE_NAME_RE = re.compile(r'gene_name "([^"]+)"')
# GENCODE: gene_type; Ensembl: gene_biotype
GENE_TYPE_RE = re.compile(r'gene_(?:bio)?type "([^"]+)"')
AUTOSOMES = {str(c) for c in range(1, 23)}


def parse_args():
    parser = argparse.ArgumentParser(description="Build a gene annotation table from a GTF.")
    parser.add_argument("-g", "--gtf", required=True, help="Path to the GENCODE/Ensembl GTF file.")
    parser.add_argument("-o", "--output", required=True, help="Output TSV path.")
    parser.add_argument("--types-output", help="Optional TSV of gene_id and gene_type for all genes.")
    parser.add_argument("--exons-output", help="Optional TSV of the merged exons of every gene.")
    return parser.parse_args()


def merged_exons(gtf):
    """Union of the exons of all transcripts of a gene: gene_id, chr, start, end, strand."""
    ex = gtf[gtf["feature"] == "exon"].copy()
    ex["gene_id"] = ex["attribute"].str.extract(GENE_ID_RE)[0].str.split(".", n=1).str[0]
    ex["chr"] = ex["seqname"].str.replace("chr", "", regex=False)
    ex["start"] = ex["start"].astype(int)
    ex["end"] = ex["end"].astype(int)
    ex = ex.dropna(subset=["gene_id"]).sort_values(["gene_id", "start", "end"])
    # A new block starts where an exon begins past everything seen so far in its gene.
    reach = ex.groupby("gene_id")["end"].cummax().shift().where(ex["gene_id"].eq(ex["gene_id"].shift()))
    ex["block"] = (ex["start"] > reach.fillna(-1)).cumsum()
    return (ex.groupby("block", sort=False)
              .agg(gene_id=("gene_id", "first"), chr=("chr", "first"), start=("start", "min"),
                   end=("end", "max"), strand=("strand", "first"))
              .reset_index(drop=True))


def main():
    args = parse_args()

    gtf_cols = ["seqname", "source", "feature", "start", "end",
                "score", "strand", "frame", "attribute"]
    gtf = pd.read_csv(args.gtf, sep="\t", comment="#", names=gtf_cols, dtype=str)

    if args.exons_output:
        exons = merged_exons(gtf)
        exons.to_csv(args.exons_output, sep="\t", header=False, index=False)
        print(f"Wrote {len(exons)} merged exons of {exons['gene_id'].nunique()} genes to {args.exons_output}")

    genes = gtf[gtf["feature"] == "gene"].copy()

    genes["gene_id"] = genes["attribute"].str.extract(GENE_ID_RE)[0].str.split(".", n=1).str[0]

    if args.types_output:
        types = genes[["gene_id"]].assign(
            gene_type=genes["attribute"].str.extract(GENE_TYPE_RE)[0].fillna("unknown"))
        types = types.dropna(subset=["gene_id"]).drop_duplicates("gene_id")
        types.to_csv(args.types_output, sep="\t", header=False, index=False)
        n_coding = int((types["gene_type"] == "protein_coding").sum())
        print(f"Wrote gene types of {len(types)} genes ({n_coding} protein-coding) to {args.types_output}")

    genes["chr"] = genes["seqname"].str.replace("chr", "", regex=False)
    genes = genes[genes["chr"].isin(AUTOSOMES)]
    genes["symbol"] = genes["attribute"].str.extract(GENE_NAME_RE)[0].fillna(genes["gene_id"])

    out = genes[["gene_id", "chr", "start", "end", "strand", "symbol"]].dropna(subset=["gene_id"])
    # Keep one record per gene (GENCODE genes are unique already, but guard anyway).
    out = out.drop_duplicates(subset=["gene_id"])

    out.to_csv(args.output, sep="\t", header=False, index=False)
    print(f"Wrote {len(out)} autosomal genes to {args.output}")


if __name__ == "__main__":
    main()
