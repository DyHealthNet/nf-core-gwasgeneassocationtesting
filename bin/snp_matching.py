# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""Match variants to the reference panel (PLINK .bim) the gene scoring uses.

The .bim's SNP ids (column 2) are what every annotation and every scoring tool is
keyed by (MAGMA --bfile, PascalX, mBAT), so GWAS and eQTL variants have to end up
with exactly these strings to be used at all. Ids built from another source's
allele columns only match where that source happens to list the alleles in the
same order as the .bim, so variants are matched on chromosome, position and the
*set* of their two alleles instead.

Used by normalize_GWAS.py, prepare_ma.py and eQTL-mapping.py
"""
import logging

import pandas as pd

logger = logging.getLogger(__name__)

COMPLEMENT = str.maketrans("ACGT", "TGCA")
KEYS = ["chr", "pos", "lo", "hi"]

# Lower-case GWAS header names per field, in order of preference. Shared by
# normalize_GWAS.py and prepare_ma.py so both read the same columns of a file
CHR_ALIASES = ["hg19chr", "chr", "chrom", "chromosome"]
POS_ALIASES = ["bp", "pos", "position", "pos_grch37", "base_pair_location"]
REF_ALIASES = ["a2", "ref", "reference", "allele2", "other_allele", "nea", "non_effect_allele"]
ALT_ALIASES = ["a1", "alt", "alternate", "allele1", "effect_allele", "ea"]
PVAL_ALIASES = ["pval", "p", "p-value", "pvalue", "p_value", "p.val", "p.value"]


def find_column(headers, aliases):
    """Index of the first alias found in ``headers`` (lower-cased names), else None"""
    for alias in aliases:
        if alias in headers:
            return headers.index(alias)
    return None


def allele_key(a, b):
    """Order-independent key for an allele pair: the two alleles sorted"""
    swap = a > b
    return a.where(~swap, b), b.where(~swap, a)


def clean_chr(chrom):
    """'chr1' / '1' -> '1'; 'X' -> '23', the code the reference .bim uses"""
    return chrom.astype(str).str.strip().str.replace("chr", "", regex=False).replace({"X": "23"})


def load_reference(bim_path):
    """Read the .bim as chr, pos, allele key (lo, hi) and ref_id"""
    logger.info(f"Loading reference SNPs from {bim_path}")
    bim = pd.read_csv(bim_path, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5],
                      names=["chr", "ref_id", "pos", "b1", "b2"],
                      dtype={"chr": str, "ref_id": str, "pos": "int64", "b1": str, "b2": str})
    bim["chr"] = clean_chr(bim["chr"])
    bim["lo"], bim["hi"] = allele_key(bim["b1"].str.upper(), bim["b2"].str.upper())
    bim = bim.drop(columns=["b1", "b2"])
    dups = bim.duplicated(KEYS)
    if dups.any():
        logger.warning(f"Reference: dropping {int(dups.sum())} duplicated chr/pos/allele entries")
        bim = bim[~dups]
    logger.info(f"Loaded {len(bim)} reference SNPs")
    return bim


def match_to_reference(df, bim, label):
    """Add the reference id of each variant as column ``ref_id`` (NaN when unmatched).

    ``df`` needs columns chr (str, cleaned), pos (int), a1, a2 (upper case) and
    snpid, the id the source itself would give the variant. A variant is the same
    when chromosome, position and the set of its two alleles agree, so allele
    order does not matter. SNVs that still do not match are retried on the other
    strand (both alleles complemented); A/T and C/G SNPs are never flipped because
    their strand cannot be told apart. Column ``strand_flipped`` marks the rows
    matched on the other strand. Logs how many matched in which way
    """
    df = df.copy()
    df["lo"], df["hi"] = allele_key(df["a1"], df["a2"])
    merged = df.merge(bim, on=KEYS, how="left")
    hit = merged["ref_id"].notna()

    # Retry unmatched non-palindromic SNVs on the other strand
    snv = merged["a1"].str.len().eq(1) & merged["a2"].str.len().eq(1)
    palindromic = merged["a1"].str.translate(COMPLEMENT).eq(merged["a2"])
    retry = ~hit & snv & ~palindromic
    flipped = pd.Series(False, index=merged.index)
    if retry.any():
        r = merged.loc[retry, ["chr", "pos", "a1", "a2"]].copy()
        r["lo"], r["hi"] = allele_key(r["a1"].str.translate(COMPLEMENT),
                                      r["a2"].str.translate(COMPLEMENT))
        r = r.reset_index().merge(bim, on=KEYS, how="inner").set_index("index")
        merged.loc[r.index, "ref_id"] = r["ref_id"]
        flipped.loc[r.index] = True

    matched = merged["ref_id"].notna()
    same_order = matched & merged["ref_id"].eq(merged["snpid"])
    on_ref_pos = merged.loc[~matched, ["chr", "pos"]].merge(
        bim[["chr", "pos"]].drop_duplicates(), on=["chr", "pos"], how="inner")

    n = len(merged)
    pct = lambda k: f"{k} ({100 * k / n:.1f}%)" if n else str(k)
    logger.info(f"{label}: reference matching of {n} variants")
    logger.info(f"  matched, id already identical:   {pct(int(same_order.sum()))}")
    logger.info(f"  matched after allele-order swap: {pct(int((matched & ~same_order & ~flipped).sum()))}")
    logger.info(f"  matched after strand flip:       {pct(int(flipped.sum()))}")
    logger.info(f"  unmatched, alleles differ:       {pct(len(on_ref_pos))}")
    logger.info(f"  unmatched, position not in ref:  {pct(int((~matched).sum()) - len(on_ref_pos))}")
    merged["strand_flipped"] = flipped
    return merged.drop(columns=["lo", "hi"])
