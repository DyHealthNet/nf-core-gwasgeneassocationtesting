#!/usr/bin/env python3
"""Convert the pipeline's normalised GWAS into the -snpandp input of VEGAS2 (vegas2v2).

Called by the VEGAS2_GWAS_CONVERTER module. The output is written to the current
directory (the Nextflow task directory):

  <prefix>.snpandp   -snpandp: "SNP P", space-separated, no header, one line per SNP ID

All GWAS SNPs are written; they are not matched to the reference panel here.
vegas2v2 does that itself: it extracts the -custom panel to the -snpandp SNPs
(plink --extract) and joins each gene's panel SNPs with -snpandp, so SNPs that are
not in the panel (or not on chr 1-22, which the -glist lacks) are never used.
The order does not matter either, vegas2v2 sorts -snpandp before using it.

Duplicate SNP IDs are dropped (the first row is kept): vegas2v2's join would
otherwise count such a SNP twice for its gene.

Steps (each one is labelled FROM -> TO in the code):
  1  normalised GWAS (+ --max-snps)   -> GWAS SNPs with their P (in memory)
  2  GWAS SNPs                        -> <prefix>.snpandp

Input format:
  --gwas  output of NORMALIZE: tab-separated with header, columns SNP and P; SNP IDs
          are already the panel's IDs (chr:pos:A1:A2)

--max-snps must equal the value passed to vegas2_mapping_converter.py.

Usage:
  vegas2_gwas_converter.py --gwas trait.tsv --prefix trait [--max-snps 0]

Python 3 standard library only.
"""
import argparse
import itertools
import sys


# ---- helpers -----------------------------------------------------------------
def die(msg):
    sys.exit(f"ERROR: {msg}")


# =============================================================================
# STEP 1  Normalised GWAS -> GWAS SNPs
#   FROM  <trait>.tsv   (NORMALIZE output: "SNP<TAB>P" with header)
#   TO    in memory: {SNP ID: P}, the first occurrence of each ID, in GWAS order
# With --max-snps N > 0 only the first N data rows are read (for quick tests).
# Same row selection as vegas2_mapping_converter.py.
# =============================================================================
def read_gwas(gwas, max_snps):
    snps = {}
    with open(gwas) as f:
        header = f.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for need in ("SNP", "P"):
            if need not in col:
                die(f"GWAS column {need} missing in {gwas} (header: {header})")
        i_snp, i_p = col["SNP"], col["P"]
        rows = itertools.islice(f, max_snps) if max_snps > 0 else f
        for line in rows:
            x = line.rstrip("\n").split("\t")
            if len(x) <= max(i_snp, i_p) or not x[i_p]:
                continue
            snps.setdefault(x[i_snp], x[i_p])
    return snps


# =============================================================================
# STEP 2  GWAS SNPs -> VEGAS2 GWAS input
#   FROM  GWAS SNPs of step 1
#   TO    <prefix>.snpandp  (-snpandp: "SNP P", no header)
# =============================================================================
def write_snpandp(snps, out):
    with open(out, "w") as fout:
        for snp, p in snps.items():
            fout.write(f"{snp} {p}\n")
    return len(snps)


# ---- main --------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gwas", required=True, help="normalised GWAS (NORMALIZE output, columns SNP and P)")
    p.add_argument("--prefix", required=True, help="prefix of the output file")
    p.add_argument("--max-snps", type=int, default=0,
                   help="read only the first N GWAS rows, for quick tests (default 0 = all)")
    return p.parse_args()


def main():
    a = parse_args()

    snps = read_gwas(a.gwas, a.max_snps)                                        # 1
    if not snps:
        die(f"no SNPs read from {a.gwas}")

    snpandp = f"{a.prefix}.snpandp"
    n = write_snpandp(snps, snpandp)                                            # 2
    print(f"SNPs:  {n} GWAS SNPs written -> {snpandp}")


if __name__ == "__main__":
    main()
