#!/usr/bin/env python3
"""Write a small human-readable summary for one gene-scoring result.

Takes any MAGMA-format ``.genes.out`` file (MAGMA, baseline, PascalX or
mBAT-combo, since they all share the same columns) and writes a ``.summary.txt``
containing a few headline statistics and the top-N genes ranked by p-value. This
is meant for a quick eyeball of the strongest gene associations without opening
the full table.
"""
import argparse

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description="Summarise a gene-scoring .genes.out file.")
    p.add_argument("--input", required=True, help="Input .genes.out file.")
    p.add_argument("--output", required=True, help="Output summary text file.")
    p.add_argument("--name", required=True, help="Label for this result (e.g. the result id).")
    p.add_argument("--top-n", type=int, default=50, help="Number of top genes to list.")
    return p.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.input, sep=r"\s+", comment="#")
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df = df.dropna(subset=["P"])

    n_genes = len(df)
    bonf = 0.05 / n_genes if n_genes else float("nan")
    n_bonf = int((df["P"] < bonf).sum()) if n_genes else 0
    n_nominal = int((df["P"] < 0.05).sum())

    top = df.sort_values("P").head(args.top_n)
    keep = [c for c in ["GENE", "CHR", "START", "STOP", "NSNPS", "ZSTAT", "P"] if c in top.columns]

    with open(args.output, "w") as out:
        out.write(f"# Gene-score summary: {args.name}\n")
        out.write(f"# source file: {args.input}\n")
        out.write("#\n")
        out.write(f"# Genes scored:              {n_genes}\n")
        if n_genes:
            out.write(f"# Bonferroni threshold:      {bonf:.3e}\n")
            out.write(f"# Genes < Bonferroni:        {n_bonf}\n")
            out.write(f"# Genes < 0.05 (nominal):    {n_nominal}\n")
            out.write(f"# Min p-value:               {df['P'].min():.3e}\n")
            out.write(f"# Median p-value:            {df['P'].median():.3e}\n")
            if "ZSTAT" in df.columns:
                zmax = pd.to_numeric(df["ZSTAT"], errors="coerce").max()
                out.write(f"# Max ZSTAT:                 {zmax:.3f}\n")
        out.write(f"#\n# Top {min(args.top_n, n_genes)} genes by p-value:\n")
        top[keep].to_csv(out, sep="\t", index=False)

    print(f"Wrote summary for {args.name} ({n_genes} genes) to {args.output}")


if __name__ == "__main__":
    main()
