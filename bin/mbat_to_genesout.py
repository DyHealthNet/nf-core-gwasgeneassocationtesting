#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""Convert a .gene.assoc.mbat table into MAGMA ``.genes.out`` format

Default is P_mBATcombo; --p-column P_mBAT / P_fastBAT reports one of its parts.
Columns are matched by name, so GCTA's own .gene.assoc.mbat files work too
"""
import argparse

import pandas as pd
from scipy.stats import norm


def parse_args():
    p = argparse.ArgumentParser(description="Convert mBAT-combo output to MAGMA .genes.out format.")
    p.add_argument("--input", required=True, help="*.gene.assoc.mbat file (mbat_combo.py or GCTA).")
    p.add_argument("--out", required=True, help="Output prefix (writes {out}.genes.out).")
    p.add_argument("--num-samples", type=int, default=0, help="GWAS sample size (N column).")
    p.add_argument("--p-column", default=None,
                   help="Exact name of the p-value column to report (e.g. P_mBAT or P_fastBAT, for mBAT "
                        "or fastBAT as methods of their own). Default: P_mBATcombo, found by name.")
    p.add_argument("--annotation", default=None,
                   help="Optional gene annotation TSV (gene_id chr start end strand symbol). Used to "
                        "fill CHR/START/STOP when the GCTA output lacks position columns (set-list mode).")
    return p.parse_args()


def load_positions(annotation):
    cols = ["gene_id", "chr", "start", "end", "strand", "symbol"]
    ann = pd.read_csv(annotation, sep="\t", header=None, names=cols, dtype=str)
    return ann.set_index("gene_id")[["chr", "start", "end"]]


def find_col(columns, *candidates):
    """Return the first column whose lowercased name contains any candidate"""
    lowered = {c.lower(): c for c in columns}
    for cand in candidates:
        for low, original in lowered.items():
            if cand in low:
                return original
    return None


def main():
    args = parse_args()
    # Tab only: fields can be empty
    with open(args.input) as fin:
        sep = "\t" if "\t" in fin.readline() else r"\s+"
    # As text, so positions stay integers when a column has an empty field
    df = pd.read_csv(args.input, sep=sep, dtype=str)

    cols = list(df.columns)
    c_gene = find_col(cols, "gene")
    c_chr = find_col(cols, "chr")
    c_start = find_col(cols, "start")
    c_end = find_col(cols, "end", "stop")
    c_nsnp = find_col(cols, "no.snp", "nsnp", "no_snp", "numsnp")
    if args.p_column:
        # Exact match: "P_mBAT" is a substring of "P_mBATcombo", so no fuzzy search here
        if args.p_column not in cols:
            raise SystemExit(f"Column {args.p_column} not in {args.input}; found columns: {cols}")
        c_p = args.p_column
    else:
        # Prefer the combined mBAT-combo p-value, fall back to a generic p-value column
        c_p = find_col(cols, "p_mbatcombo", "mbatcombo") or find_col(cols, "pvalue", "p_value") or find_col(cols, "p")

    if c_gene is None or c_p is None:
        raise SystemExit(f"Could not locate gene/p-value columns in {args.input}; found columns: {cols}")

    out = pd.DataFrame({
        "GENE": df[c_gene].astype(str),
        "CHR": df[c_chr] if c_chr else "NA",
        "START": df[c_start] if c_start else "NA",
        "STOP": df[c_end] if c_end else "NA",
        "NSNPS": df[c_nsnp] if c_nsnp else 0,
        "N": args.num_samples,
        "P": pd.to_numeric(df[c_p], errors="coerce"),
    })
    out["NPARAM"] = out["NSNPS"]

    # Positions from the gene annotation, set-list output lacks them
    if args.annotation:
        pos = load_positions(args.annotation)
        joined = out[["GENE"]].join(pos, on="GENE")
        if not c_chr or not c_start or not c_end:
            missing = pd.Series(True, index=out.index)
        else:
            missing = out[["CHR", "START", "STOP"]].isna().any(axis=1)
        for col, src in (("CHR", "chr"), ("START", "start"), ("STOP", "end")):
            out[col] = out[col].astype(object)
            out.loc[missing, col] = joined.loc[missing, src].values

        # Not in the annotation (e.g. chrX via trans-eQTL): no position, MAGMA can't read it
        no_pos = out[["CHR", "START", "STOP"]].isna().any(axis=1)
        if no_pos.any():
            print(f"Dropped {int(no_pos.sum())} genes without a position in {args.annotation}: "
                  + ", ".join(out.loc[no_pos, "GENE"].head(10))
                  + (" ..." if no_pos.sum() > 10 else ""))
            out = out[~no_pos]

    out = out.dropna(subset=["P"])
    bad = (out["P"] < 0) | (out["P"] > 1)
    if bad.any():
        raise SystemExit(f"ERROR: {int(bad.sum())} p values of {args.input} lie outside [0, 1] "
                         f"(e.g. {', '.join(out.loc[bad, 'GENE'].head(5))})")

    p_clamped = out["P"].clip(lower=1e-300, upper=1.0 - 1e-15)
    out["ZSTAT"] = (-norm.ppf(p_clamped)).round(5)

    out = out[["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]]
    out.to_csv(f"{args.out}.genes.out", sep="\t", index=False)
    print(f"Wrote {len(out)} gene scores to {args.out}.genes.out")


if __name__ == "__main__":
    main()
