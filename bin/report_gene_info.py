#!/usr/bin/env python3
"""Gene information for the Streamlit report from a GENCODE/Ensembl GTF.

--types-output: gene_id / gene_type of all genes (all chromosomes)
--exons-output: merged exons of every gene (gene_id, chr, start, end, strand)

Both are headerless TSVs, gene_id without version. Kept apart from the gene annotation
(pascalx_mbat_combo_report_mapping_converter.py), which PascalX and mBAT read by column
position.
"""
import argparse
import re
import pandas as pd

GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
# GENCODE: gene_type; Ensembl: gene_biotype
GENE_TYPE_RE = re.compile(r'gene_(?:bio)?type "([^"]+)"')


def parse_args():
    parser = argparse.ArgumentParser(description="Gene types and merged exons from a GTF for the report.")
    parser.add_argument("-g", "--gtf", required=True, help="Path to the GENCODE/Ensembl GTF file.")
    parser.add_argument("--types-output", required=True, help="TSV of gene_id and gene_type for all genes.")
    parser.add_argument("--exons-output", required=True, help="TSV of the merged exons of every gene.")
    return parser.parse_args()


def merged_exons(gtf):
    """Union of the exons of all transcripts of a gene: gene_id, chr, start, end, strand"""
    ex = gtf[gtf["feature"] == "exon"].copy()
    ex["gene_id"] = ex["attribute"].str.extract(GENE_ID_RE)[0].str.split(".", n=1).str[0]
    ex["chr"] = ex["seqname"].str.replace("chr", "", regex=False)
    ex["start"] = ex["start"].astype(int)
    ex["end"] = ex["end"].astype(int)
    ex = ex.dropna(subset=["gene_id"]).sort_values(["gene_id", "start", "end"])
    # A new block starts where an exon begins past everything seen so far in its gene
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

    exons = merged_exons(gtf)
    exons.to_csv(args.exons_output, sep="\t", header=False, index=False)
    print(f"Wrote {len(exons)} merged exons of {exons['gene_id'].nunique()} genes to {args.exons_output}")

    genes = gtf[gtf["feature"] == "gene"].copy()
    genes["gene_id"] = genes["attribute"].str.extract(GENE_ID_RE)[0].str.split(".", n=1).str[0]
    types = genes[["gene_id"]].assign(
        gene_type=genes["attribute"].str.extract(GENE_TYPE_RE)[0].fillna("unknown"))
    types = types.dropna(subset=["gene_id"]).drop_duplicates("gene_id")
    types.to_csv(args.types_output, sep="\t", header=False, index=False)
    n_coding = int((types["gene_type"] == "protein_coding").sum())
    print(f"Wrote gene types of {len(types)} genes ({n_coding} protein-coding) to {args.types_output}")


if __name__ == "__main__":
    main()
