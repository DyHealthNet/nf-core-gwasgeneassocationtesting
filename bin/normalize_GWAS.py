#!/usr/bin/env python3
import argparse
import os
import sys
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
import logging

# Define missing values
MISSING_VALUES = {'', '.', 'NA', 'N/A', 'nan', 'NaN', 'NULL', 'null', 'None'}

# Setup logger
logger = logging.getLogger(__name__)


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _allele_key(a, b):
    """Order-independent key for an allele pair: the two alleles sorted."""
    swap = a > b
    return a.where(~swap, b), b.where(~swap, a)


def load_reference(bim_path):
    """Read the PLINK .bim the gene scoring uses (MAGMA --bfile, PascalX, mBAT).

    Its SNP ids (column 2) are what every annotation file is keyed by, so the
    GWAS has to end up with exactly these strings to be matched at all.
    """
    logger.info(f"Loading reference SNPs from {bim_path}")
    bim = pd.read_csv(bim_path, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5],
                      names=["chr", "ref_id", "pos", "b1", "b2"],
                      dtype={"chr": str, "ref_id": str, "pos": "int64", "b1": str, "b2": str})
    bim["chr"] = bim["chr"].str.replace("chr", "", regex=False).replace({"X": "23"})
    bim["lo"], bim["hi"] = _allele_key(bim["b1"].str.upper(), bim["b2"].str.upper())
    bim = bim.drop(columns=["b1", "b2"])
    dups = bim.duplicated(["chr", "pos", "lo", "hi"])
    if dups.any():
        logger.warning(f"Reference: dropping {int(dups.sum())} duplicated chr/pos/allele entries")
        bim = bim[~dups]
    logger.info(f"Loaded {len(bim)} reference SNPs")
    return bim


def match_to_reference(gwas, bim, phenocode):
    """Replace each GWAS SNP id by the reference panel's id for the same variant.

    A variant is the same when chromosome, position and the *set* of its two
    alleles agree, so the GWAS allele order (effect/other allele, which is not
    REF/ALT) no longer matters. SNVs that still do not match are retried on the
    opposite strand (both alleles complemented); A/T and C/G SNPs are never
    flipped because their strand cannot be told apart. P-values carry no
    direction, so neither the swap nor the flip changes them.
    """
    gwas = gwas.copy()
    gwas["lo"], gwas["hi"] = _allele_key(gwas["a1"], gwas["a2"])
    keys = ["chr", "pos", "lo", "hi"]

    merged = gwas.merge(bim, on=keys, how="left")
    hit = merged["ref_id"].notna()

    # Retry unmatched non-palindromic SNVs on the other strand.
    snv = merged["a1"].str.len().eq(1) & merged["a2"].str.len().eq(1)
    palindromic = merged["a1"].str.translate(COMPLEMENT).eq(merged["a2"])
    retry = ~hit & snv & ~palindromic
    flipped = pd.Series(False, index=merged.index)
    if retry.any():
        r = merged.loc[retry, ["chr", "pos", "a1", "a2"]].copy()
        r["lo"], r["hi"] = _allele_key(r["a1"].str.translate(COMPLEMENT),
                                       r["a2"].str.translate(COMPLEMENT))
        r = r.reset_index().merge(bim, on=keys, how="inner").set_index("index")
        merged.loc[r.index, "ref_id"] = r["ref_id"]
        flipped.loc[r.index] = True

    matched = merged["ref_id"].notna()
    same_order = matched & merged["ref_id"].eq(merged["snpid"])
    on_ref_pos = merged.loc[~matched, ["chr", "pos"]].merge(
        bim[["chr", "pos"]].drop_duplicates(), on=["chr", "pos"], how="inner")

    n = len(merged)
    pct = lambda k: f"{k} ({100 * k / n:.1f}%)" if n else str(k)
    logger.info(f"{phenocode}: reference matching of {n} GWAS SNPs")
    logger.info(f"  matched, id already identical:   {pct(int(same_order.sum()))}")
    logger.info(f"  matched after allele-order swap: {pct(int((matched & ~same_order & ~flipped).sum()))}")
    logger.info(f"  matched after strand flip:       {pct(int(flipped.sum()))}")
    logger.info(f"  unmatched, alleles differ:       {pct(len(on_ref_pos))}")
    logger.info(f"  unmatched, position not in ref:  {pct(int((~matched).sum()) - len(on_ref_pos))}")

    out = merged.loc[matched, ["ref_id", "p"]].rename(columns={"ref_id": "snpid"})
    dups = out.duplicated("snpid")
    if dups.any():
        # Two GWAS rows can describe the same reference variant (e.g. a strand
        # duplicate); keep the first, as MAGMA would only use one anyway.
        logger.warning(f"{phenocode}: {int(dups.sum())} GWAS rows map to an already used "
                       f"reference SNP and were dropped")
        out = out[~dups]
    return out


def process_and_normalize(file_path,
                          phenocode,
                          chr_idx, pos_idx, ref_idx, alt_idx,
                          pval_idx, pval_neglog10, sep, bim_path=None):
    """
    Normalize a single GWAS summary statistics file.
    Always writes into the current working directory (CWD).
    Outputs only SNPID and P-value. With a reference .bim, SNPID is the
    reference panel's own id for the variant (see match_to_reference);
    without one it is CHR:POS:REF:ALT built from the given columns.
    """
    logger.info(f"Processing {phenocode}: {file_path}")
    norm_filepath = os.path.join(os.getcwd(), str(phenocode) + ".tsv")

    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Input file not found: {file_path}")

    header = pd.read_csv(file_path, sep=sep, nrows=0).columns
    headers = [h.strip().lower() for h in header]

    # Auto-detect column indices from headers if available
    for alias in ['hg19chr', 'chr', 'chrom', 'chromosome']:
        if alias in headers:
            chr_idx = headers.index(alias)
            logger.info(f"Auto-detected chromosome column '{alias}' at index {chr_idx}")
            break

    for alias in ['bp', 'pos', 'position', 'pos_grch37', 'base_pair_location']:
        if alias in headers:
            pos_idx = headers.index(alias)
            logger.info(f"Auto-detected position column '{alias}' at index {pos_idx}")
            break

    for alias in ['a2', 'ref', 'reference', 'allele2', 'other_allele']:
        if alias in headers:
            ref_idx = headers.index(alias)
            logger.info(f"Auto-detected reference allele column '{alias}' at index {ref_idx}")
            break

    for alias in ['a1', 'alt', 'alternate', 'allele1', 'effect_allele']:
        if alias in headers:
            alt_idx = headers.index(alias)
            logger.info(f"Auto-detected alternate allele column '{alias}' at index {alt_idx}")
            break

    for alias in ['pval', 'p', 'p-value', 'pvalue', 'p_value', 'p.val', 'p.value']:
        if alias in headers:
            pval_idx = headers.index(alias)
            logger.info(f"Auto-detected p-value column '{alias}' at index {pval_idx}")
            break

    logger.info(f"Using column indices: CHR={chr_idx}, POS={pos_idx}, REF={ref_idx}, ALT={alt_idx}, PVAL={pval_idx}")

    idx = [chr_idx, pos_idx, ref_idx, alt_idx, pval_idx]
    gwas = pd.read_csv(file_path, sep=sep, usecols=idx, dtype=str, keep_default_na=False)
    col = header
    df = pd.DataFrame({
        "chr": gwas[col[chr_idx]].str.strip().str.replace("chr", "", regex=False).replace({"X": "23"}),
        "pos": pd.to_numeric(gwas[col[pos_idx]], errors="coerce"),
        "a2":  gwas[col[ref_idx]].str.strip().str.upper(),
        "a1":  gwas[col[alt_idx]].str.strip().str.upper(),
        "p":   pd.to_numeric(gwas[col[pval_idx]].where(~gwas[col[pval_idx]].isin(MISSING_VALUES)),
                             errors="coerce"),
    })
    del gwas
    total = len(df)
    invalid = df["pos"].isna() | df["p"].isna() | df["a1"].isin(MISSING_VALUES) | df["a2"].isin(MISSING_VALUES)
    if invalid.any():
        logger.warning(f"{phenocode}: skipping {int(invalid.sum())} variants with a missing or "
                       f"non-numeric position, allele or p-value")
        df = df[~invalid]
    df["pos"] = df["pos"].astype("int64")
    if pval_neglog10:
        # Convert -log10(p) to p-value
        df["p"] = 10 ** (-df["p"])

    # The id the old code wrote, CHR:POS:REF:ALT from the given columns.
    df["snpid"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + df["a2"] + ":" + df["a1"]

    if bim_path:
        out = match_to_reference(df, load_reference(bim_path), phenocode)
    else:
        logger.warning(f"{phenocode}: no reference .bim given; ids are CHR:POS:REF:ALT from the "
                       f"input columns and only match the reference where that order agrees")
        out = df[["snpid", "p"]]

    out.to_csv(norm_filepath, sep="\t", index=False, header=["SNP", "P"])
    logger.info(f"{phenocode}: Completed - read {total} variants, wrote {len(out)}")
    return norm_filepath


def main():
    parser = argparse.ArgumentParser(description="Normalize a single GWAS summary statistics file")
    parser.add_argument("--input-files", required=True, help="TSV with two columns: <gwas_file> <phenocode>")
    parser.add_argument("--max-workers", type=int, default=4, help="Maximum number of parallel workers")
    parser.add_argument("--chr-col", type=int, required=True, help="Column index for chromosome (1-based)")
    parser.add_argument("--pos-col", type=int, required=True, help="Column index for position (1-based)")
    parser.add_argument("--ref-col", type=int, required=True, help="Column index for reference allele (1-based)")
    parser.add_argument("--alt-col", type=int, required=True, help="Column index for alternate allele (1-based)")
    parser.add_argument("--pval-col", type=int, required=True, help="Column index for p-value (1-based)")
    parser.add_argument("--sep", type=str, required=True)
    parser.add_argument("--pval-neglog10", action="store_true")
    parser.add_argument("--bim", default=None,
                        help="Reference PLINK .bim; SNP ids are replaced by its ids for the same "
                             "chromosome, position and allele pair (recommended)")
    parser.add_argument("--log-level", type=str, default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"], help="Logging level")

    args = parser.parse_args()
    
    # Decode escape sequences in separator
    sep = args.sep.encode().decode('unicode_escape')
    
    # Configure logging
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=[
            logging.StreamHandler(sys.stderr)
        ],
        force=True
    )
    
    logger.info("Starting normalization script...")
    logger.info(f"Reading input files from: {args.input_files}")
    
    input_files_dt = pd.read_csv(args.input_files, header=None, names=["phenocode", "file_path"], sep="\t")
    logger.info(f"Loaded {len(input_files_dt)} files to normalize")
    logger.info(f"Files: {input_files_dt.to_dict('records')}")
    
    logger.info(f"Submitting {len(input_files_dt)} tasks to executor...")
    
    with ProcessPoolExecutor(max_workers=args.max_workers) as executor:
        futures = []
        for idx, row in input_files_dt.iterrows():
            logger.info(f"Submitting task for {row['phenocode']}: {row['file_path']}")
            future = executor.submit(
                process_and_normalize, 
                row['file_path'], 
                row['phenocode'], 
                args.chr_col - 1,  # Convert to 0-based
                args.pos_col - 1,  # Convert to 0-based
                args.ref_col - 1,  # Convert to 0-based
                args.alt_col - 1,  # Convert to 0-based
                args.pval_col - 1,  # Convert to 0-based
                args.pval_neglog10, 
                sep,
                args.bim
            )
            futures.append(future)
        
        logger.info(f"Submitted {len(futures)} tasks, waiting for completion...")
        
        for future in as_completed(futures):
            try:
                normalized_file = future.result()
                logger.info(f"Successfully generated {normalized_file}")
            except Exception as e:
                logger.error(f"Failed to process file: {e}", exc_info=True)
                exit(1)


if __name__ == "__main__":
    main()