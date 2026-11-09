#!/usr/bin/env python3
"""

!!CURRENTLY UNUSED!!

Meta-analyse gene-level results of several GWAS, exactly like `magma --meta genes=`.

Works for every scoring method of the pipeline, because they all write MAGMA's
.genes.out format (GENE CHR START STOP NSNPS NPARAM N ZSTAT P).

Per gene, over the datasets that scored it (MAGMA's fixed-effects meta-analysis):
    Z_i      = probit(1 - P_i)                            (from the P column, as MAGMA does;
                                                           falls back to ZSTAT when P is 0 or 1)
    ZSTAT    = sum_i sqrt(N_i) * Z_i / sqrt(sum_i N_i)     (sample-size weighted Stouffer)
    P        = upper tail of ZSTAT                        (one-sided, like MAGMA's gene P)
    N        = sum_i N_i
    NSNPS    = mean_i NSNPS_i, rounded half up
    NPARAM   = mean_i NPARAM_i, rounded half up
    DATASETS = number of datasets that scored the gene
    CHR/START/STOP from the first dataset that has the gene.
A gene scored in only one dataset keeps that dataset's Z (the weights cancel).

Validated against MAGMA v1.10 `--meta genes=` on two real results (4,481 genes):
every column identical, ZSTAT and P written with MAGMA's 5 significant digits.
"""
import argparse
import math
import sys

from statistics import NormalDist

import numpy as np
import pandas as pd

COLUMNS = ["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", nargs="+", required=True,
                        help=".genes.out files to combine, one per GWAS (order sets CHR/START/STOP precedence)")
    parser.add_argument("--out", required=True, help="Output .genes.out path")
    return parser.parse_args()


def read_genes_out(path):
    df = pd.read_csv(path, sep=r"\s+")
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        sys.exit(f"ERROR: {path} lacks column(s) {', '.join(missing)}; expected MAGMA .genes.out format")
    df = df[COLUMNS].copy()
    df["GENE"] = df["GENE"].astype(str)
    for c in ["NSNPS", "NPARAM", "N", "ZSTAT", "P"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["Z"] = [z_from_p(p, z) for p, z in zip(df["P"], df["ZSTAT"])]
    # A gene without a usable Z (or N) did not contribute to that dataset.
    return df[df["Z"].notna() & df["N"].gt(0)].drop_duplicates("GENE")


_NORMAL = NormalDist()


def z_from_p(p, zstat):
    """Gene Z from its one-sided p-value, Z = probit(1 - p), as MAGMA's --meta does.

    The P column carries more precision than the printed ZSTAT for Z near 0; at
    p = 0 or 1 the probit is infinite, so the method's own ZSTAT is used instead.
    """
    if p is not None and 0 < p < 1:
        return -_NORMAL.inv_cdf(p)
    return zstat if pd.notna(zstat) else np.nan


def round_half_up(x):
    return np.floor(x + 0.5).astype("int64")


def meta_analyse(frames):
    long = pd.concat([f.assign(_dataset=i) for i, f in enumerate(frames)], ignore_index=True)
    long["_w"] = np.sqrt(long["N"])
    long["_wz"] = long["_w"] * long["Z"]

    grouped = long.groupby("GENE", sort=False)
    first = grouped[["CHR", "START", "STOP"]].first()
    out = pd.DataFrame({
        "CHR": first["CHR"],
        "START": first["START"],
        "STOP": first["STOP"],
        "NSNPS": round_half_up(grouped["NSNPS"].mean()),
        "NPARAM": round_half_up(grouped["NPARAM"].mean()),
        "N": grouped["N"].sum().astype("int64"),
        "DATASETS": grouped.size(),
        "ZSTAT": grouped["_wz"].sum() / np.sqrt(grouped["N"].sum()),
    })
    out["P"] = [0.5 * math.erfc(z / math.sqrt(2)) for z in out["ZSTAT"]]
    # MAGMA lists genes by position; keep that order.
    out = out.reset_index().sort_values(["CHR", "START", "GENE"], kind="stable")
    return out[["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "DATASETS", "ZSTAT", "P"]]


def main():
    args = parse_args()
    frames = []
    for path in args.inputs:
        df = read_genes_out(path)
        print(f"Read {len(df)} genes from {path}")
        frames.append(df)
    out = meta_analyse(frames)
    counts = out["DATASETS"].value_counts().sort_index()
    print(f"Meta-analysed {len(out)} genes; by number of datasets: "
          + ", ".join(f"{k}: {v}" for k, v in counts.items()))
    # MAGMA's precision, so a MAGMA meta-analysis is literally identical to --meta.
    for c in ["ZSTAT", "P"]:
        out[c] = out[c].map(lambda v: f"{v:.5g}")
    out.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
