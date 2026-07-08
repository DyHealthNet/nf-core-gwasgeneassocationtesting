#!/usr/bin/env python3
"""Convert a raw GWAS summary statistics file into GCTA COJO ``.ma`` format.

mBAT-combo (GCTA) needs effect sizes, which the pipeline's ``normalize`` step
discards (it keeps only SNP id + p-value). This script therefore reads the
*raw* GWAS file and emits the eight COJO columns:

    SNP  A1  A2  freq  b  se  p  N

where A1 is the *effect* allele, A2 the *other* allele and ``freq`` the frequency
of A1. The SNP id is rebuilt as ``CHR:POS:REF:ALT`` exactly like ``normalize`` so
it matches the reference panel ``.bim`` ids. All column indices are 1-based to
match the convention used elsewhere in the pipeline. The file is streamed line by
line so it scales to multi-GB inputs.
"""
import argparse
import gzip
import sys

MISSING = {"", ".", "na", "n/a", "nan", "null", "none"}


def parse_args():
    p = argparse.ArgumentParser(description="Build a GCTA .ma file from a raw GWAS file.")
    p.add_argument("--input", required=True, help="Raw GWAS summary statistics file (optionally gzipped).")
    p.add_argument("--output", required=True, help="Output .ma path.")
    p.add_argument("--chr-col", type=int, required=True, help="1-based chromosome column (for the SNP id).")
    p.add_argument("--pos-col", type=int, required=True, help="1-based position column (for the SNP id).")
    p.add_argument("--ref-col", type=int, required=True, help="1-based REF allele column (for the SNP id).")
    p.add_argument("--alt-col", type=int, required=True, help="1-based ALT allele column (for the SNP id).")
    p.add_argument("--effect-allele-col", type=int, required=True, help="1-based effect allele (A1) column.")
    p.add_argument("--other-allele-col", type=int, required=True, help="1-based other allele (A2) column.")
    p.add_argument("--freq-col", type=int, required=True, help="1-based effect-allele frequency column.")
    p.add_argument("--beta-col", type=int, required=True, help="1-based effect size (beta) column.")
    p.add_argument("--se-col", type=int, required=True, help="1-based standard error column.")
    p.add_argument("--pval-col", type=int, required=True, help="1-based p-value column.")
    p.add_argument("--num-samples", type=int, required=True, help="GWAS sample size (N column).")
    p.add_argument("--sep", type=str, default="\t", help="Input field separator.")
    return p.parse_args()


def is_missing(v):
    return v.strip().lower() in MISSING


def main():
    args = parse_args()
    sep = args.sep.encode().decode("unicode_escape")

    opener = gzip.open if args.input.endswith(".gz") else open
    idx = {
        "chr": args.chr_col - 1, "pos": args.pos_col - 1,
        "ref": args.ref_col - 1, "alt": args.alt_col - 1,
        "a1": args.effect_allele_col - 1, "a2": args.other_allele_col - 1,
        "freq": args.freq_col - 1, "b": args.beta_col - 1,
        "se": args.se_col - 1, "p": args.pval_col - 1,
    }
    max_idx = max(idx.values())

    written = skipped = 0
    with opener(args.input, "rt") as fin, open(args.output, "w") as fout:
        fout.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")
        next(fin)  # skip header
        for line in fin:
            f = line.rstrip("\n").split(sep)
            if len(f) <= max_idx:
                skipped += 1
                continue
            freq, b, se, p = f[idx["freq"]], f[idx["b"]], f[idx["se"]], f[idx["p"]]
            if any(is_missing(v) for v in (freq, b, se, p)):
                skipped += 1
                continue
            chrom = f[idx["chr"]].replace("chr", "")
            snp = f"{chrom}:{f[idx['pos']]}:{f[idx['ref']]}:{f[idx['alt']]}"
            fout.write(f"{snp}\t{f[idx['a1']]}\t{f[idx['a2']]}\t{freq}\t{b}\t{se}\t{p}\t{args.num_samples}\n")
            written += 1

    print(f"Wrote {written} variants to {args.output} (skipped {skipped})", file=sys.stderr)


if __name__ == "__main__":
    main()
