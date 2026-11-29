#!/usr/bin/env python3
"""Convert a VEGAS2 gene-based result (-out <name> -> <name>.out) into the MAGMA
.genes.out layout that every gene-scoring tool of the nf-core pipeline emits:

    GENE  CHR  START  STOP  NSNPS  NPARAM  N  ZSTAT  P     (tab-separated)

Same conventions as the pipeline's other converters (mbat_combo_output_converter.py):
  NPARAM = NSNPS, N = GWAS sample size, ZSTAT = -qnorm(P) with P clamped to
  [1e-300, 1 - 1e-15] and rounded to 5 decimals, P copied unchanged.
The VEGAS2 columns nSims, Test, Best-SNP and SNP-pvalue are dropped.

One row per gene: VEGAS2 writes genes with P < 0.001 twice (vegas2v2's hapsims
runs the 1e6-simulation step a second time and appends its result too). Both
rows are 1e6-simulation estimates that differ only by simulation noise; the
first one is kept and the dropped genes are reported on stderr.

Steps (each one is labelled FROM -> TO in the code):
  1  <name>.out (VEGAS2 result)  -> one VEGAS2 row per gene (in memory)
  2  VEGAS2 rows                 -> <name>.genes.out

Usage: vegas2_output_converter.py <vegas.out> [num_samples] [output.genes.out]
  num_samples defaults to 0 (as in the pipeline's converters)
  output defaults to the input name with .out replaced by .genes.out
  Python 3 standard library only
"""
import argparse
import re
import sys
from statistics import NormalDist

GENES_OUT_HEADER = ["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]
NUMBER = re.compile(r"[0-9.eE+-]+")


def parse_p(s):
    """The p-value as a float, or None if it is not a number (e.g. NA)."""
    try:
        return float(s) if NUMBER.fullmatch(s) else None
    except ValueError:
        return None


def zstat(p):
    """-qnorm(P) with P clamped to [1e-300, 1 - 1e-15], rounded to 5 decimals."""
    z = f"{-NormalDist().inv_cdf(min(max(p, 1e-300), 1 - 1e-15)):.5f}"
    return "0.00000" if z == "-0.00000" else z


# =============================================================================
# STEP 1  VEGAS2 output -> one VEGAS2 row per gene
#   FROM  <name>.out   "Chr Gene nSNPs nSims Start Stop Test Pvalue Best-SNP SNP-pvalue"
#                      (space-separated, text fields in double quotes)
#   TO    in memory: [VEGAS2 columns] per gene, first row of each gene, quotes removed
# =============================================================================
def read_vegas(path):
    rows, seen, dups = [], set(), []
    with open(path) as f:
        h = f.readline().split()
        if len(h) < 8 or h[0] != "Chr" or h[1] != "Gene" or h[7] != "Pvalue":
            sys.exit(f"Not a VEGAS2 gene-based result: {path}")
        for line in f:
            x = line.replace('"', "").split()
            if not x:
                continue
            if x[1] in seen:  # VEGAS2 duplicate, keep the first row
                dups.append(x[1])
                continue
            seen.add(x[1])
            rows.append(x)
    if dups:
        print("Note: kept the first of two VEGAS2 rows for: " + " ".join(dups), file=sys.stderr)
    return rows


# =============================================================================
# STEP 2  VEGAS2 rows -> MAGMA .genes.out (input order kept)
#   FROM  VEGAS2 rows of step 1
#   TO    <name>.genes.out   "GENE CHR START STOP NSNPS NPARAM N ZSTAT P" (tab-separated)
#
#   Gene -> GENE, Chr -> CHR, Start/Stop -> START/STOP, nSNPs -> NSNPS = NPARAM,
#   Pvalue -> P (unchanged) and ZSTAT = -qnorm(Pvalue), N = num_samples.
# =============================================================================
def write_genes_out(rows, n, out):
    no_p = []
    written = 0
    with open(out, "w") as f:
        f.write("\t".join(GENES_OUT_HEADER) + "\n")
        for chrom, gene, nsnps, _nsims, start, stop, _test, pvalue, *_ in rows:
            p = parse_p(pvalue)
            if p is None:
                no_p.append(gene)
                continue
            f.write("\t".join([gene, chrom, start, stop, nsnps, nsnps, str(n), zstat(p), pvalue]) + "\n")
            written += 1
    if no_p:
        print("Note: skipped genes without a numeric Pvalue: " + " ".join(no_p), file=sys.stderr)
    return written


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vegas_out", help="VEGAS2 gene-based result (<name>.out)")
    p.add_argument("num_samples", nargs="?", type=int, default=0, help="GWAS sample size (N column, default 0)")
    p.add_argument("output", nargs="?", help="output file (default <name>.genes.out)")
    a = p.parse_args()
    out = a.output or a.vegas_out.removesuffix(".out") + ".genes.out"

    rows = read_vegas(a.vegas_out)                          # 1 <name>.out -> one row per gene
    written = write_genes_out(rows, a.num_samples, out)     # 2 rows -> <name>.genes.out
    print(f"Wrote {written} genes to {out}")


if __name__ == "__main__":
    main()
