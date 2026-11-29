#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""Convert a raw GWAS summary statistics file into GCTA COJO ``.ma`` format.

Reads the raw GWAS (the SNP P converters drop the effect sizes) and writes
SNP A1 A2 freq b se p N, with A1 = effect allele. Columns by header name like
the other GWAS converters, --*-col only as fallback. OR -> b = ln(OR); ids and strand flips via
match_to_reference. Missing freq is NA; mbat_combo.py takes it from the panel
"""
import argparse
import logging
import re
import sys

import numpy as np
import pandas as pd

from snp_matching import (ALT_ALIASES, CHR_ALIASES, COMPLEMENT, POS_ALIASES, PVAL_ALIASES,
                          REF_ALIASES, RowFilter, clean_chr, find_column, load_reference,
                          match_to_reference, parse_numbers, position_invalid, pvalue_invalid)

logger = logging.getLogger("mbat_combo_gwas_converter")

MISSING = {"", ".", "NA", "N/A", "nan", "NaN", "NULL", "null", "None"}
CHUNK_ROWS = 2_000_000

BETA_ALIASES = ["beta", "b", "effect", "effect_size", "logor", "log_or", "es"]
OR_ALIASES = ["or", "odds_ratio"]
SE_ALIASES = ["se", "stderr", "std_err", "standard_error", "se_beta", "sebeta", "logor_se"]
FREQ_ALIASES = ["freq", "frq", "eaf", "af", "a1freq", "freq1", "effect_allele_freq",
                "effect_allele_frequency"]
# Ricopili (PGC "daner") files give the A1 frequency in controls and in cases,
# FRQ_U_<n> / FRQ_A_<n>; controls are the better population estimate
FREQ_PREFIXES = ["frq_u_", "freq_u_", "frq_a_", "freq_a_"]
EFFECT_ALIASES = ["effect_allele", "ea"] + ALT_ALIASES
OTHER_ALIASES = ["other_allele", "nea", "non_effect_allele"] + REF_ALIASES
# Column names the allele tag in "effect_a2" / "freq_a1" headers refers to
TAGGED_ALLELE = {"a1": ["a1", "allele1"], "a2": ["a2", "allele2"]}
TAGGED_BETA = re.compile(r"^(?:beta|effect|b)_(a1|a2)$")
TAGGED_OR = re.compile(r"^or_(a1|a2)$")
TAGGED_FREQ = re.compile(r"^(?:freq|frq|af|eaf)_(a1|a2)$")


def find_tagged(headers, pattern):
    """(index, allele tag) of the first header matching ``pattern``, else (None, None)"""
    for i, h in enumerate(headers):
        m = pattern.match(h)
        if m:
            return i, m.group(1)
    return None, None


def resolve_columns(headers, args):
    """0-based column index per field, the effect-allele tag of beta/freq and whether b is an OR"""
    def pick(aliases, fallback, what, param, required=True):
        fb = fallback - 1 if fallback is not None else None
        idx = find_column(headers, aliases, what, fb)
        if idx is None and fb is not None:
            if not 0 <= fb < len(headers):
                sys.exit(f"ERROR: {param} {fallback} is outside the {len(headers)} columns")
            idx = fb
        if idx is None and required:
            sys.exit(f"ERROR: no {what} column found (header: {headers}); "
                     f"set params.{param} (1-based column number)")
        return idx

    cols = {"chr": pick(CHR_ALIASES, args.chr_col, "chromosome", "chr_col"),
            "pos": pick(POS_ALIASES, args.pos_col, "position", "pos_col"),
            "p": pick(PVAL_ALIASES, args.pval_col, "p-value", "norm_pval_col"),
            "se": pick(SE_ALIASES, args.se_col, "standard error", "ma_se_col")}

    # Effect size: a tagged header says which allele it belongs to
    is_or = False
    cols["b"], beta_tag = find_tagged(headers, TAGGED_BETA)
    if cols["b"] is None:
        cols["b"], beta_tag = find_tagged(headers, TAGGED_OR)
        is_or = cols["b"] is not None
    beta_fb = args.beta_col - 1 if args.beta_col is not None else None
    if cols["b"] is None:
        cols["b"] = find_column(headers, BETA_ALIASES, "effect size", beta_fb)
    if cols["b"] is None:
        cols["b"] = find_column(headers, OR_ALIASES, "odds ratio", beta_fb)
        is_or = cols["b"] is not None
    if cols["b"] is None:
        cols["b"] = pick([], args.beta_col, "effect size (beta or OR)", "ma_beta_col")

    if beta_tag:
        cols["a1"] = pick(TAGGED_ALLELE[beta_tag], None, f"{beta_tag} allele", "ma_effect_allele_col")
        other = "a2" if beta_tag == "a1" else "a1"
        cols["a2"] = pick(TAGGED_ALLELE[other], None, f"{other} allele", "ma_other_allele_col")
    else:
        cols["a1"] = pick(EFFECT_ALIASES, args.effect_allele_col, "effect allele", "ma_effect_allele_col")
        cols["a2"] = pick([a for a in OTHER_ALIASES if a != headers[cols["a1"]]],
                          args.other_allele_col, "other allele", "ma_other_allele_col")

    # Frequency and the column naming its allele (None: it is of the effect allele);
    # orientation is decided per row in build()
    freq_tag = None
    cols["freq"], freq_tag = find_tagged(headers, TAGGED_FREQ)
    if cols["freq"] is None:
        cols["freq"] = find_column(headers, FREQ_ALIASES, "allele frequency",
                                   args.freq_col - 1 if args.freq_col is not None else None)
        if cols["freq"] is None:
            for prefix in FREQ_PREFIXES:
                cols["freq"] = next((i for i, h in enumerate(headers) if h.startswith(prefix)), None)
                if cols["freq"] is not None:
                    # Ricopili frequencies are of A1
                    freq_tag = "a1"
                    break
        if cols["freq"] is None:
            cols["freq"] = pick([], args.freq_col, "frequency", "ma_freq_col", required=False)
    freq_allele, freq_unknown = None, False
    if freq_tag and headers[cols["a1"]] not in TAGGED_ALLELE[freq_tag]:
        freq_allele = find_column(headers, TAGGED_ALLELE[freq_tag], f"{freq_tag} allele")
        freq_unknown = freq_allele is None
    if freq_allele is not None:
        cols["freq_allele"] = freq_allele
    return cols, is_or, freq_unknown


def build(args):
    sep = args.sep.encode().decode("unicode_escape")
    raw_header = pd.read_csv(args.input, sep=sep, nrows=0).columns
    headers = [h.strip().lower() for h in raw_header]
    cols, is_or, freq_unknown = resolve_columns(headers, args)
    for field, idx in cols.items():
        logger.info(f"{field}: {'not available' if idx is None else repr(raw_header[idx])}")
    if is_or:
        logger.info("Effect size is an odds ratio; writing b = ln(OR)")
    if freq_unknown:
        logger.warning("Frequency column names an allele column that is missing; frequency dropped "
                       "(mbat_combo.py takes it from the panel)")
        cols["freq"] = None
    elif "freq_allele" in cols:
        logger.info("Frequency belongs to another allele column; oriented per row to the effect allele")

    bim = load_reference(args.bim)
    used = sorted({i for i in cols.values() if i is not None})
    if len(used) < sum(1 for k, i in cols.items() if i is not None and k != "freq_allele"):
        sys.exit(f"ERROR: one column is used for two fields: "
                 f"{ {k: raw_header[i] for k, i in cols.items() if i is not None} }; set the column options")
    seen = set()
    rows = RowFilter(args.input)
    total = written = no_freq = 0
    with open(args.output, "w") as fout:
        fout.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")
        reader = pd.read_csv(args.input, sep=sep, usecols=used, dtype=str,
                             keep_default_na=False, chunksize=CHUNK_ROWS)
        for n, chunk in enumerate(reader):
            name = lambda field: raw_header[cols[field]]
            num = {f: parse_numbers(chunk[name(f)], MISSING) for f in ("pos", "b", "se", "p")}
            if cols["freq"] is not None:
                num["freq"] = parse_numbers(chunk[name("freq")], MISSING)
            else:
                none = pd.Series(False, index=chunk.index)
                num["freq"] = (pd.Series(np.nan, index=chunk.index), none, none)
            df = pd.DataFrame({
                "chr": clean_chr(chunk[name("chr")]),
                "pos": num["pos"][0],
                "a1": chunk[name("a1")].str.strip().str.upper(),
                "a2": chunk[name("a2")].str.strip().str.upper(),
                "b": num["b"][0],
                "se": num["se"][0],
                "p": num["p"][0],
                "freq": num["freq"][0],
            })
            total += len(df)
            b_bad = ~np.isfinite(df["b"])
            if is_or:
                b_bad |= ~(df["b"] > 0)
            df = rows.apply(df, missing={
                "chromosome": chunk[name("chr")].str.strip().isin(MISSING),
                "position": num["pos"][1],
                "allele": df["a1"].isin(MISSING) | df["a2"].isin(MISSING),
                "effect size": num["b"][1],
                "standard error": num["se"][1],
                "p-value": num["p"][1],
            }, invalid={
                "position not numeric": num["pos"][2],
                "position not a positive whole number": position_invalid(df["pos"]),
                "effect size not numeric": num["b"][2],
                "effect size not finite" + (" or OR <= 0" if is_or else ""): b_bad,
                "standard error not numeric": num["se"][2],
                "standard error not finite or <= 0": ~np.isfinite(df["se"]) | ~(df["se"] > 0),
                "p-value not numeric": num["p"][2],
                "p-value not finite or outside [0, 1]": pvalue_invalid(df["p"]),
                "frequency not numeric": num["freq"][2],
                "frequency outside [0, 1]": df["freq"].notna() & ~df["freq"].between(0, 1),
            }).copy()
            if is_or:
                df["b"] = np.log(df["b"])
            df["pos"] = df["pos"].astype("int64")
            if "freq_allele" in cols:
                # Per row: keep if the frequency's allele is the effect allele, 1 - freq if it is
                # the other one, else NA
                fa = chunk.loc[df.index, name("freq_allele")].str.strip().str.upper()
                df["freq"] = np.where(fa == df["a1"], df["freq"],
                                      np.where(fa == df["a2"], 1 - df["freq"], np.nan))
            df["snpid"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + df["a2"] + ":" + df["a1"]

            m = match_to_reference(df, bim, f"{args.input} chunk {n}")
            m = m[m["ref_id"].notna() & ~m["ref_id"].isin(seen)]
            m = m[~m["ref_id"].duplicated()]
            seen.update(m["ref_id"])
            # Put strand-flipped alleles on the panel strand
            flip = m["strand_flipped"]
            for allele in ("a1", "a2"):
                m.loc[flip, allele] = m.loc[flip, allele].str.translate(COMPLEMENT)
            no_freq += int(m["freq"].isna().sum())
            out = m[["ref_id", "a1", "a2", "freq", "b", "se", "p"]].assign(N=args.num_samples)
            out.to_csv(fout, sep="\t", header=False, index=False, na_rep="NA")
            written += len(out)

    rows.report(args.max_invalid_fraction)
    invalid_n = sum(rows.missing.values()) + sum(rows.invalid.values())
    logger.info(f"Read {total} variants: {invalid_n} with a missing/invalid value skipped; wrote {written} matched to the reference panel to {args.output} "
                f"({no_freq} without a frequency)")
    if written == 0:
        sys.exit(f"ERROR: no variant of {args.input} matched the reference panel {args.bim}; "
                 f"check the detected columns above")


def parse_args():
    b = argparse.ArgumentParser(description="Build a GCTA .ma file from a raw GWAS file.")
    b.add_argument("--input", required=True, help="Raw GWAS summary statistics file (optionally gzipped).")
    b.add_argument("--output", required=True, help="Output .ma path.")
    b.add_argument("--bim", required=True, help="Reference PLINK .bim whose SNP ids the .ma uses.")
    b.add_argument("--num-samples", type=int, required=True, help="GWAS sample size (N column).")
    b.add_argument("--sep", type=str, default="\t", help="Input field separator.")
    b.add_argument("--max-invalid-fraction", type=float, default=0.01,
                   help="Stop when more than this share of rows has invalid values [0.01].")
    for field in ["chr", "pos", "pval", "effect-allele", "other-allele", "freq", "beta", "se"]:
        b.add_argument(f"--{field}-col", type=int, default=None,
                       help=f"1-based {field} column, used only when its header is not recognised.")
    # Ignored, the SNP id comes from the reference panel
    b.add_argument("--ref-col", type=int, default=None, help=argparse.SUPPRESS)
    b.add_argument("--alt-col", type=int, default=None, help=argparse.SUPPRESS)
    return b.parse_args()


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
                        handlers=[logging.StreamHandler(sys.stderr)])
    args = parse_args()
    build(args)


if __name__ == "__main__":
    main()
