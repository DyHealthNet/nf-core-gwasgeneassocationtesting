#!/usr/bin/env python3
"""Convert a GCTA mBAT-combo result into MAGMA ``.genes.out`` format.

GCTA writes ``{prefix}.gene.assoc.mbat`` with (when ``--mBAT-print-all-p`` is used)
the mBAT, fastBAT and mBAT-combo p-values per gene. We keep the combined
mBAT-combo p-value and rewrite the table into the shared MAGMA column layout so
that the downstream MultiQC / summary steps treat every gene-scoring method the
same way:

    GENE  CHR  START  STOP  NSNPS  NPARAM  N  ZSTAT  P

Column names in the GCTA output have changed slightly across versions, so the
relevant columns are matched case-insensitively / by fuzzy name rather than by
fixed position.
"""
import argparse

import pandas as pd
from scipy.stats import norm


def parse_args():
    p = argparse.ArgumentParser(description="Convert GCTA mBAT-combo output to MAGMA .genes.out format.")
    p.add_argument("--input", required=True, help="GCTA *.gene.assoc.mbat file.")
    p.add_argument("--out", required=True, help="Output prefix (writes {out}.genes.out).")
    p.add_argument("--num-samples", type=int, default=0, help="GWAS sample size (N column).")
    p.add_argument("--annotation", default=None,
                   help="Optional gene annotation TSV (gene_id chr start end strand symbol). Used to "
                        "fill CHR/START/STOP when the GCTA output lacks position columns (set-list mode).")
    return p.parse_args()


def load_positions(annotation):
    cols = ["gene_id", "chr", "start", "end", "strand", "symbol"]
    ann = pd.read_csv(annotation, sep="\t", header=None, names=cols, dtype=str)
    return ann.set_index("gene_id")[["chr", "start", "end"]]


def find_col(columns, *candidates):
    """Return the first column whose lowercased name contains any candidate."""
    lowered = {c.lower(): c for c in columns}
    for cand in candidates:
        for low, original in lowered.items():
            if cand in low:
                return original
    return None


def main():
    args = parse_args()
    df = pd.read_csv(args.input, sep=r"\s+")

    cols = list(df.columns)
    c_gene = find_col(cols, "gene")
    c_chr = find_col(cols, "chr")
    c_start = find_col(cols, "start")
    c_end = find_col(cols, "end", "stop")
    c_nsnp = find_col(cols, "no.snp", "nsnp", "no_snp", "numsnp")
    # Prefer the combined mBAT-combo p-value, fall back to a generic p-value column.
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

    # Set-list output has no position columns; fill them from the gene annotation.
    if args.annotation and (not c_chr or not c_start or not c_end):
        pos = load_positions(args.annotation)
        joined = out[["GENE"]].join(pos, on="GENE")
        out["CHR"] = joined["chr"].values
        out["START"] = joined["start"].values
        out["STOP"] = joined["end"].values

    out = out.dropna(subset=["P"])

    p_clamped = out["P"].clip(lower=1e-300, upper=1.0 - 1e-15)
    out["ZSTAT"] = (-norm.ppf(p_clamped)).round(5)

    out = out[["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]]
    out.to_csv(f"{args.out}.genes.out", sep="\t", index=False)
    print(f"Wrote {len(out)} gene scores to {args.out}.genes.out")


if __name__ == "__main__":
    main()
