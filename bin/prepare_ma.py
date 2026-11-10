#!/usr/bin/env python3
"""Convert a raw GWAS summary statistics file into GCTA COJO ``.ma`` format.

mBAT-combo (GCTA) needs effect sizes, which the pipeline's ``normalize`` step
discards (it keeps only SNP id + p-value). This script therefore reads the
*raw* GWAS file and emits the eight COJO columns:

    SNP  A1  A2  freq  b  se  p  N

where A1 is the *effect* allele, A2 the *other* allele and ``freq`` the frequency
of A1.

Columns are found by header name, like ``normalize`` (same aliases, see
snp_matching), so files with different layouts can share one run; the 1-based
``--*-col`` options are only used for fields whose header is not recognised.
The effect allele is the one a ``<beta|effect>_<a1|a2>`` / ``<freq>_<a1|a2>``
header names, else an ``effect_allele`` / ``a1`` column. An odds ratio is turned
into b = ln(OR). Variants get the reference panel's id via match_to_reference,
the same way ``normalize`` does, and strand-flipped variants get their alleles
complemented so that GCTA and mbat_combo_fork.R align them to the panel.

Variants without a usable frequency are written with freq ``NA``; the
``fill-freq`` command replaces it by the panel frequency (from ``gcta64 --freq``)
because GCTA and the R driver both drop SNPs whose GWAS and panel frequencies
differ by more than 0.2.
"""
import argparse
import logging
import re
import sys

import numpy as np
import pandas as pd

from snp_matching import (ALT_ALIASES, CHR_ALIASES, COMPLEMENT, POS_ALIASES, PVAL_ALIASES,
                          REF_ALIASES, clean_chr, find_column, load_reference, match_to_reference)

logger = logging.getLogger("prepare_ma")

MISSING = {"", ".", "NA", "N/A", "nan", "NaN", "NULL", "null", "None"}
CHUNK_ROWS = 2_000_000

BETA_ALIASES = ["beta", "b", "effect", "effect_size", "logor", "log_or", "es"]
OR_ALIASES = ["or", "odds_ratio"]
SE_ALIASES = ["se", "stderr", "std_err", "standard_error", "se_beta", "sebeta", "logor_se"]
FREQ_ALIASES = ["freq", "frq", "eaf", "af", "a1freq", "freq1", "effect_allele_freq",
                "effect_allele_frequency"]
# Ricopili (PGC "daner") files give the A1 frequency in controls and in cases,
# FRQ_U_<n> / FRQ_A_<n>; controls are the better population estimate.
FREQ_PREFIXES = ["frq_u_", "freq_u_", "frq_a_", "freq_a_"]
EFFECT_ALIASES = ["effect_allele", "ea"] + ALT_ALIASES
OTHER_ALIASES = ["other_allele", "nea", "non_effect_allele"] + REF_ALIASES
# Column names the allele tag in "effect_a2" / "freq_a1" headers refers to.
TAGGED_ALLELE = {"a1": ["a1", "allele1"], "a2": ["a2", "allele2"]}
TAGGED_BETA = re.compile(r"^(?:beta|effect|b)_(a1|a2)$")
TAGGED_OR = re.compile(r"^or_(a1|a2)$")
TAGGED_FREQ = re.compile(r"^(?:freq|frq|af|eaf)_(a1|a2)$")


def find_tagged(headers, pattern):
    """(index, allele tag) of the first header matching ``pattern``, else (None, None)."""
    for i, h in enumerate(headers):
        m = pattern.match(h)
        if m:
            return i, m.group(1)
    return None, None


def resolve_columns(headers, args):
    """0-based column index per field, the effect-allele tag of beta/freq and whether b is an OR."""
    def pick(aliases, fallback, what, required=True):
        idx = find_column(headers, aliases)
        if idx is None and fallback is not None:
            idx = fallback - 1
        if idx is None and required:
            sys.exit(f"ERROR: no {what} column found (header: {headers}); "
                     f"set the matching --*-col option")
        return idx

    cols = {"chr": pick(CHR_ALIASES, args.chr_col, "chromosome"),
            "pos": pick(POS_ALIASES, args.pos_col, "position"),
            "p": pick(PVAL_ALIASES, args.pval_col, "p-value"),
            "se": pick(SE_ALIASES, args.se_col, "standard error")}

    # Effect size: a tagged header says which allele it belongs to.
    is_or = False
    cols["b"], beta_tag = find_tagged(headers, TAGGED_BETA)
    if cols["b"] is None:
        cols["b"], beta_tag = find_tagged(headers, TAGGED_OR)
        is_or = cols["b"] is not None
    if cols["b"] is None:
        cols["b"] = find_column(headers, BETA_ALIASES)
    if cols["b"] is None:
        cols["b"] = find_column(headers, OR_ALIASES)
        is_or = cols["b"] is not None
    if cols["b"] is None:
        cols["b"] = pick([], args.beta_col, "effect size (beta or OR)")

    if beta_tag:
        cols["a1"] = pick(TAGGED_ALLELE[beta_tag], None, f"{beta_tag} allele")
        other = "a2" if beta_tag == "a1" else "a1"
        cols["a2"] = pick(TAGGED_ALLELE[other], None, f"{other} allele")
    else:
        cols["a1"] = pick(EFFECT_ALIASES, args.effect_allele_col, "effect allele")
        cols["a2"] = pick([a for a in OTHER_ALIASES if a != headers[cols["a1"]]],
                          args.other_allele_col, "other allele")

    # Frequency, flipped later when it belongs to the other allele.
    freq_of_other = False
    cols["freq"], freq_tag = find_tagged(headers, TAGGED_FREQ)
    if cols["freq"] is not None:
        freq_of_other = headers[cols["a1"]] not in TAGGED_ALLELE[freq_tag]
    else:
        cols["freq"] = find_column(headers, FREQ_ALIASES)
        if cols["freq"] is None:
            for prefix in FREQ_PREFIXES:
                cols["freq"] = next((i for i, h in enumerate(headers) if h.startswith(prefix)), None)
                if cols["freq"] is not None:
                    # Ricopili frequencies are of A1.
                    freq_of_other = headers[cols["a1"]] not in TAGGED_ALLELE["a1"]
                    break
        if cols["freq"] is None:
            cols["freq"] = pick([], args.freq_col, "frequency", required=False)
    return cols, is_or, freq_of_other


def to_number(s):
    return pd.to_numeric(s.where(~s.isin(MISSING)), errors="coerce")


def build(args):
    sep = args.sep.encode().decode("unicode_escape")
    raw_header = pd.read_csv(args.input, sep=sep, nrows=0).columns
    headers = [h.strip().lower() for h in raw_header]
    cols, is_or, freq_of_other = resolve_columns(headers, args)
    for field, idx in cols.items():
        logger.info(f"{field}: {'not available' if idx is None else repr(raw_header[idx])}")
    if is_or:
        logger.info("Effect size is an odds ratio; writing b = ln(OR)")
    if freq_of_other:
        logger.info("Frequency is of the other allele; writing 1 - freq")

    bim = load_reference(args.bim)
    used = sorted({i for i in cols.values() if i is not None})
    seen = set()
    total = invalid_n = written = no_freq = 0
    with open(args.output, "w") as fout:
        fout.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")
        reader = pd.read_csv(args.input, sep=sep, usecols=used, dtype=str,
                             keep_default_na=False, chunksize=CHUNK_ROWS)
        for n, chunk in enumerate(reader):
            name = lambda field: raw_header[cols[field]]
            df = pd.DataFrame({
                "chr": clean_chr(chunk[name("chr")]),
                "pos": to_number(chunk[name("pos")]),
                "a1": chunk[name("a1")].str.strip().str.upper(),
                "a2": chunk[name("a2")].str.strip().str.upper(),
                "b": to_number(chunk[name("b")]),
                "se": to_number(chunk[name("se")]),
                "p": to_number(chunk[name("p")]),
                "freq": to_number(chunk[name("freq")]) if cols["freq"] is not None else np.nan,
            })
            total += len(df)
            if is_or:
                df["b"] = np.log(df["b"].where(df["b"] > 0))
            invalid = (df["pos"].isna() | df["b"].isna() | df["se"].isna() | ~(df["se"] > 0)
                       | df["p"].isna() | df["a1"].isin(MISSING) | df["a2"].isin(MISSING))
            invalid_n += int(invalid.sum())
            df = df[~invalid].copy()
            df["pos"] = df["pos"].astype("int64")
            if freq_of_other:
                df["freq"] = 1 - df["freq"]
            df.loc[~df["freq"].between(0, 1), "freq"] = np.nan
            df["snpid"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + df["a2"] + ":" + df["a1"]

            m = match_to_reference(df, bim, f"{args.input} chunk {n}")
            m = m[m["ref_id"].notna() & ~m["ref_id"].isin(seen)]
            m = m[~m["ref_id"].duplicated()]
            seen.update(m["ref_id"])
            # Put strand-flipped alleles on the panel strand.
            flip = m["strand_flipped"]
            for allele in ("a1", "a2"):
                m.loc[flip, allele] = m.loc[flip, allele].str.translate(COMPLEMENT)
            no_freq += int(m["freq"].isna().sum())
            out = m[["ref_id", "a1", "a2", "freq", "b", "se", "p"]].assign(N=args.num_samples)
            out.to_csv(fout, sep="\t", header=False, index=False, na_rep="NA")
            written += len(out)

    logger.info(f"Read {total} variants: {invalid_n} with a missing/invalid allele, effect, SE or p "
                f"skipped; wrote {written} matched to the reference panel to {args.output} "
                f"({no_freq} without a frequency)")
    if written == 0:
        sys.exit(f"ERROR: no variant of {args.input} matched the reference panel {args.bim}; "
                 f"check the detected columns above")


def fill_freq(args):
    """Replace freq NA by the panel frequency of A1 (gcta64 --freq: AF is of its A1)."""
    ma = pd.read_csv(args.ma, sep="\t", dtype={"SNP": str, "A1": str, "A2": str},
                     keep_default_na=False, na_values=["NA"])
    frq = pd.read_csv(args.frq, sep="\t", usecols=["SNP", "A1", "AF"], dtype={"SNP": str, "A1": str})
    frq = frq.drop_duplicates("SNP").set_index("SNP")
    missing = ma["freq"].isna()
    ref = frq.reindex(ma.loc[missing, "SNP"])
    same = ref["A1"].to_numpy() == ma.loc[missing, "A1"].to_numpy()
    ma.loc[missing, "freq"] = np.where(same, ref["AF"].to_numpy(), 1 - ref["AF"].to_numpy())
    unresolved = ma["freq"].isna()
    logger.info(f"Filled {int(missing.sum() - unresolved.sum())} frequencies from the panel; "
                f"dropped {int(unresolved.sum())} variants the panel has no frequency for")
    ma[~unresolved].to_csv(args.output, sep="\t", index=False)


def parse_args():
    p = argparse.ArgumentParser(description="Build a GCTA .ma file from a raw GWAS file.")
    sub = p.add_subparsers(dest="command", required=True)

    b = sub.add_parser("build", help="Raw GWAS file -> .ma")
    b.add_argument("--input", required=True, help="Raw GWAS summary statistics file (optionally gzipped).")
    b.add_argument("--output", required=True, help="Output .ma path.")
    b.add_argument("--bim", required=True, help="Reference PLINK .bim whose SNP ids the .ma uses.")
    b.add_argument("--num-samples", type=int, required=True, help="GWAS sample size (N column).")
    b.add_argument("--sep", type=str, default="\t", help="Input field separator.")
    for field in ["chr", "pos", "pval", "effect-allele", "other-allele", "freq", "beta", "se"]:
        b.add_argument(f"--{field}-col", type=int, default=None,
                       help=f"1-based {field} column, used only when its header is not recognised.")
    # Accepted for the old interface; the SNP id now comes from the reference panel.
    b.add_argument("--ref-col", type=int, default=None, help=argparse.SUPPRESS)
    b.add_argument("--alt-col", type=int, default=None, help=argparse.SUPPRESS)

    f = sub.add_parser("fill-freq", help="Fill missing .ma frequencies from a gcta64 --freq file")
    f.add_argument("--ma", required=True, help=".ma file with NA frequencies.")
    f.add_argument("--frq", required=True, help="gcta64 --freq output (.frq).")
    f.add_argument("--output", required=True, help="Output .ma path.")
    return p.parse_args()


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
                        handlers=[logging.StreamHandler(sys.stderr)])
    args = parse_args()
    build(args) if args.command == "build" else fill_freq(args)


if __name__ == "__main__":
    main()
