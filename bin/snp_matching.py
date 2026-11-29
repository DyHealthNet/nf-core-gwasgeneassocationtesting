# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""Match variants to the reference panel (PLINK .bim) the gene scoring uses.

The .bim's SNP ids (column 2) are what every annotation and every scoring tool is
keyed by (MAGMA --bfile, PascalX, mBAT), so GWAS and eQTL variants have to end up
with exactly these strings to be used at all. Ids built from another source's
allele columns only match where that source happens to list the alleles in the
same order as the .bim, so variants are matched on chromosome, position and the
*set* of their two alleles instead.

Used by the GWAS converters (magma_pascalx_baseline_gwas_converter.py,
vegas2_gwas_converter.py, mbat_combo_gwas_converter.py), snp2gene_eqtl.py,
snp2gene_positional.py and hic_utils.py
"""
import logging

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

COMPLEMENT = str.maketrans("ACGT", "TGCA")
KEYS = ["chr", "pos", "lo", "hi"]

# Lower-case GWAS header names per field, in order of preference. Shared by
# all GWAS converters so they read the same columns of a file
CHR_ALIASES = ["hg19chr", "chr", "chrom", "chromosome"]
POS_ALIASES = ["bp", "pos", "position", "pos_grch37", "base_pair_location"]
REF_ALIASES = ["a2", "ref", "reference", "allele2", "other_allele", "nea", "non_effect_allele"]
ALT_ALIASES = ["a1", "alt", "alternate", "allele1", "effect_allele", "ea"]
PVAL_ALIASES = ["pval", "p", "p-value", "pvalue", "p_value", "p.val", "p.value"]


def find_column(headers, aliases, what=None, fallback=None):
    """Index of the column whose (lower-cased) header is one of ``aliases``, else None.

    Several such columns are ambiguous: then ``fallback`` (0-based index from the
    user) must name one of them, otherwise the run stops, because a wrong guess
    would silently score the wrong column"""
    hits = [i for i, h in enumerate(headers) if h in aliases]
    if len(hits) <= 1:
        return hits[0] if hits else None
    if fallback in hits:
        return fallback
    raise SystemExit(f"ERROR: several columns could be the {what or 'same field'}: "
                     f"{[headers[i] for i in hits]}. Set its column index to pick one.")


class RowFilter:
    """Drops bad GWAS rows and counts them per reason.

    Missing values (empty, NA, ...) are only reported. Present but impossible values
    (non-numeric, p outside [0, 1], SE <= 0, infinite effects, ...) count as invalid:
    a few occur in real files, many mean a broken file or a wrong column, so report()
    stops when more than ``max_fraction`` of all rows are invalid"""

    def __init__(self, label):
        self.label = label
        self.total = 0
        self.missing = {}
        self.invalid = {}

    def apply(self, df, missing, invalid):
        """missing / invalid: {reason: boolean mask over df}; each row counts once,
        missing reasons first. Returns the remaining rows"""
        self.total += len(df)
        bad = pd.Series(False, index=df.index)
        for store, masks in ((self.missing, missing), (self.invalid, invalid)):
            for reason, mask in masks.items():
                new = pd.Series(mask, index=df.index).astype(bool) & ~bad
                store[reason] = store.get(reason, 0) + int(new.sum())
                bad |= new
        return df[~bad]

    def report(self, max_fraction):
        for kind, store in (("missing", self.missing), ("invalid", self.invalid)):
            for reason, n in store.items():
                if n:
                    logger.warning(f"{self.label}: dropped {n} rows, {kind}: {reason}")
        n_invalid = sum(self.invalid.values())
        if self.total and n_invalid > max_fraction * self.total:
            raise SystemExit(
                f"ERROR: {self.label}: {n_invalid} of {self.total} rows "
                f"({100 * n_invalid / self.total:.2f}%) have invalid values (see the warnings "
                f"above), more than the allowed {100 * max_fraction:g}% "
                f"(gwas_max_invalid_fraction). The file is probably broken or a column was "
                f"misread; check the detected columns.")


def parse_numbers(raw, missing_values):
    """Strings -> (numbers, missing mask, non-numeric mask)"""
    s = raw.astype(str).str.strip()
    missing = raw.isna() | s.isin(missing_values)
    num = pd.to_numeric(s.where(~missing), errors="coerce")
    return num, missing, num.isna() & ~missing


def position_invalid(pos):
    """Not a finite positive whole number"""
    finite = np.isfinite(pos)
    return ~finite | (pos <= 0) | (np.floor(pos.where(finite, 0)) != pos.where(finite, 0))


def pvalue_invalid(p):
    """Not finite or outside [0, 1]; p = 0 (underflow) is allowed"""
    return ~np.isfinite(p) | (p < 0) | (p > 1)


def allele_key(a, b):
    """Order-independent key for an allele pair: the two alleles sorted"""
    swap = a > b
    return a.where(~swap, b), b.where(~swap, a)


# PLINK chromosome codes; the reference .bim uses these for the non-autosomes
PLINK_CHROM = {"X": "23", "Y": "24", "XY": "25", "M": "26", "MT": "26"}


def clean_chr(chrom):
    """'chr1' / '1' -> '1'; 'X' / 'chrX' -> '23', 'Y' -> '24', 'XY' -> '25', 'M' / 'MT' -> '26'
    (PLINK codes, as in the reference .bim). Every mapping and every GWAS converter uses this, so
    GTF, Hi-C, eQTL and panel chromosomes compare equal"""
    c = chrom.astype(str).str.strip().str.replace("^chr", "", regex=True, case=False).str.upper()
    return c.replace(PLINK_CHROM)


def load_reference(bim_path):
    """Read the .bim as chr, pos, allele key (lo, hi) and ref_id"""
    logger.info(f"Loading reference SNPs from {bim_path}")
    bim = pd.read_csv(bim_path, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5],
                      names=["chr", "ref_id", "pos", "b1", "b2"],
                      dtype={"chr": str, "ref_id": str, "pos": "int64", "b1": str, "b2": str})
    bim["chr"] = clean_chr(bim["chr"])
    bim["lo"], bim["hi"] = allele_key(bim["b1"].str.upper(), bim["b2"].str.upper())
    bim = bim.drop(columns=["b1", "b2"])
    # One id, one variant: a GWAS SNP matched to the second of two variants with the same
    # id would get the genotypes of the first in every tool that reads the panel by id
    dup_id = bim["ref_id"].duplicated(keep=False)
    if dup_id.any():
        conflicting = bim[dup_id].drop_duplicates(["ref_id"] + KEYS)["ref_id"]
        conflicting = conflicting[conflicting.duplicated()].unique()
        if len(conflicting):
            raise SystemExit(f"ERROR: {bim_path}: {len(conflicting)} SNP ids name different variants "
                             f"(e.g. {', '.join(map(str, conflicting[:5]))}). Give every variant its "
                             f"own id, e.g. with plink --set-all-var-ids.")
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
