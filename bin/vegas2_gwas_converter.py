#!/usr/bin/env python3
"""Convert a raw GWAS into the -snpandp input of VEGAS2 (vegas2v2).

Called by the VEGAS2_GWAS_CONVERTER module, once per GWAS. The output is written to
the current directory (the Nextflow task directory):

  <prefix>.snpandp   -snpandp: "SNP P", space-separated, no header, one line per SNP

SNP is the reference panel's own id for the variant (matched by chromosome, position
and allele pair, see snp_matching.match_to_reference), so it matches the -custom panel
built by VEGAS2_MAPPING_CONVERTER, which also reads this file for its SNP list.
GWAS rows that match no panel variant are dropped; of several rows matching the same
panel variant the first is kept (vegas2v2's join would otherwise count it twice).

Steps (each one is labelled FROM -> TO in the code):
  1  raw GWAS header              -> column of each field (by header name, --*-col fallback)
  2  raw GWAS rows                -> valid rows (bad rows dropped and counted, RowFilter)
  3  valid rows + panel .bim      -> panel-matched SNPs with their P (+ --max-snps)
  4  panel-matched SNPs           -> <prefix>.snpandp

Input formats:
  --gwas  raw GWAS summary statistics (optionally gzipped), separator --sep; columns
          chromosome, position, the two alleles and the p-value, found by header name
          (aliases in snp_matching.py); --chr-col ... --pval-col (1-based) only for
          headers that are not recognised
  --bim   plink .bim whose SNP ids the output uses

Usage:
  vegas2_gwas_converter.py --gwas trait.tsv.gz --bim EUR.bim --prefix trait --sep $'\\t' \\
      [--chr-col 3 ...] [--max-invalid-fraction 0.01] [--max-snps 0]
"""
import argparse
import logging
import sys

import numpy as np
import pandas as pd

from snp_matching import (ALT_ALIASES, CHR_ALIASES, POS_ALIASES, PVAL_ALIASES, REF_ALIASES,
                          RowFilter, clean_chr, find_column, load_reference, match_to_reference,
                          parse_numbers, position_invalid, pvalue_invalid)

logger = logging.getLogger("vegas2_gwas_converter")

MISSING_VALUES = {'', '.', 'NA', 'N/A', 'nan', 'NaN', 'NULL', 'null', 'None'}


# =============================================================================
# STEP 1  Raw GWAS header -> column index of each field
#   FROM  header line of --gwas
#   TO    0-based index per field; header name first, the --*-col value as fallback
# =============================================================================
def resolve_columns(header, args):
    headers = [h.strip().lower() for h in header]

    def detect(aliases, col, what, param):
        idx = col - 1 if col is not None else None
        found = find_column(headers, aliases, what, idx)
        if found is not None:
            logger.info(f"Auto-detected {what} column '{header[found]}' at index {found}")
            return found
        if idx is None:
            raise SystemExit(f"ERROR: {args.gwas}: no {what} column found in the header "
                             f"{list(header)}; set --{param} (1-based column number).")
        if not 0 <= idx < len(header):
            raise SystemExit(f"ERROR: --{param} {col} is outside the {len(header)} columns of {args.gwas}.")
        logger.info(f"Using {what} column '{header[idx]}' at index {idx} from --{param}")
        return idx

    cols = {"chr": detect(CHR_ALIASES, args.chr_col, "chromosome", "chr_col"),
            "pos": detect(POS_ALIASES, args.pos_col, "position", "pos_col"),
            "ref": detect(REF_ALIASES, args.ref_col, "reference allele", "ref_col"),
            "alt": detect(ALT_ALIASES, args.alt_col, "alternate allele", "alt_col"),
            "p":   detect(PVAL_ALIASES, args.pval_col, "p-value", "norm_pval_col")}
    if len(set(cols.values())) < len(cols):
        raise SystemExit(f"ERROR: {args.gwas}: one column is used for two fields "
                         f"{ {k: header[i] for k, i in cols.items()} }; set the column options.")
    return cols


# =============================================================================
# STEP 2  Raw GWAS rows -> valid rows
#   FROM  the five columns of step 1
#   TO    in memory: chr (PLINK code), pos, a1, a2, p, snpid (CHR:POS:REF:ALT)
# Missing values are dropped and reported; impossible ones (p outside [0, 1],
# non-numeric or non-whole positions) also count towards --max-invalid-fraction.
# =============================================================================
def read_valid_rows(args, sep):
    header = pd.read_csv(args.gwas, sep=sep, nrows=0).columns
    cols = resolve_columns(header, args)
    name = {k: header[i] for k, i in cols.items()}

    gwas = pd.read_csv(args.gwas, sep=sep, usecols=sorted(cols.values()), dtype=str,
                       keep_default_na=False)
    pos, pos_missing, pos_nonnum = parse_numbers(gwas[name["pos"]], MISSING_VALUES)
    p, p_missing, p_nonnum = parse_numbers(gwas[name["p"]], MISSING_VALUES)
    df = pd.DataFrame({
        "chr": clean_chr(gwas[name["chr"]]),
        "pos": pos,
        "a2":  gwas[name["ref"]].str.strip().str.upper(),
        "a1":  gwas[name["alt"]].str.strip().str.upper(),
        "p":   p,
    })
    chr_missing = gwas[name["chr"]].str.strip().isin(MISSING_VALUES)
    del gwas

    rows = RowFilter(args.prefix)
    df = rows.apply(df,
                    missing={"chromosome": chr_missing, "position": pos_missing,
                             "allele": df["a1"].isin(MISSING_VALUES) | df["a2"].isin(MISSING_VALUES),
                             "p-value": p_missing},
                    invalid={"position not numeric": pos_nonnum,
                             "position not a positive whole number": position_invalid(df["pos"]),
                             "p-value not numeric": p_nonnum,
                             "p-value not finite or outside [0, 1]": pvalue_invalid(df["p"])})
    rows.report(args.max_invalid_fraction)
    df["pos"] = df["pos"].astype("int64")
    df["snpid"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + df["a2"] + ":" + df["a1"]
    return df, rows.total


# =============================================================================
# STEP 3  Valid rows + panel .bim -> panel-matched SNPs
#   FROM  rows of step 2, --bim
#   TO    in memory: snpid (panel id), p; first row per panel SNP, in GWAS order
# P-values carry no direction, so neither an allele swap nor a strand flip changes them.
# With --max-snps N > 0 only the first N SNPs are kept (for quick tests).
# =============================================================================
def match_to_panel(df, bim_path, label, max_snps):
    merged = match_to_reference(df, load_reference(bim_path), label)
    out = merged.loc[merged["ref_id"].notna(), ["ref_id", "p"]].rename(columns={"ref_id": "snpid"})
    dups = out.duplicated("snpid")
    if dups.any():
        logger.warning(f"{label}: {int(dups.sum())} GWAS rows map to an already used "
                       f"reference SNP and were dropped")
        out = out[~dups]
    if max_snps > 0:
        out = out.head(max_snps)
    return out


# =============================================================================
# STEP 4  Panel-matched SNPs -> VEGAS2 GWAS input
#   FROM  SNPs of step 3
#   TO    <prefix>.snpandp  (-snpandp: "SNP P", space-separated, no header)
# =============================================================================
def write_snpandp(out, path):
    out.to_csv(path, sep=" ", index=False, header=False)


# ---- main --------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gwas", required=True, help="raw GWAS summary statistics (optionally gzipped)")
    p.add_argument("--bim", required=True, help="reference panel .bim whose SNP ids the output uses")
    p.add_argument("--prefix", required=True, help="prefix of the output file")
    p.add_argument("--sep", required=True, help="field separator of --gwas (escape sequences allowed)")
    for field, what in [("chr", "chromosome"), ("pos", "position"), ("ref", "reference allele"),
                        ("alt", "alternate allele"), ("pval", "p-value")]:
        p.add_argument(f"--{field}-col", type=int, default=None,
                       help=f"1-based {what} column, used only when its header is not recognised")
    p.add_argument("--max-invalid-fraction", type=float, default=0.01,
                   help="stop when more than this share of rows has invalid values [0.01]")
    p.add_argument("--max-snps", type=int, default=0,
                   help="keep only the first N panel-matched SNPs, for quick tests (default 0 = all)")
    return p.parse_args()


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
                        handlers=[logging.StreamHandler(sys.stderr)])
    args = parse_args()
    sep = args.sep.encode().decode("unicode_escape")

    df, total = read_valid_rows(args, sep)                                      # 1, 2
    out = match_to_panel(df, args.bim, args.prefix, args.max_snps)              # 3
    if out.empty:
        raise SystemExit(f"ERROR: {args.prefix}: no variant of {args.gwas} matched the reference "
                         f"{args.bim}; check the genome build and the detected columns above.")

    snpandp = f"{args.prefix}.snpandp"
    write_snpandp(out, snpandp)                                                 # 4
    logger.info(f"{args.prefix}: read {total} variants, wrote {len(out)} panel SNPs -> {snpandp}")


if __name__ == "__main__":
    main()
