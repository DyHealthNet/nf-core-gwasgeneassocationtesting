#!/usr/bin/env python3
"""Convert raw GWAS summary statistics into the GWAS input of MAGMA (--pval), PascalX,
the baselines (mean_snp_pvalue.py) and the report's SNP p-values (build_report_data.py).

Writes <name>.pval (name = first column of --input-files; columns SNP, P) to the
current directory; SNP is the reference panel's own id for the variant, so it matches
the --bfile panel.
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
import logging

from snp_matching import (ALT_ALIASES, CHR_ALIASES, POS_ALIASES, PVAL_ALIASES, REF_ALIASES,
                          RowFilter, clean_chr, find_column, load_reference, match_to_reference,
                          parse_numbers, position_invalid, pvalue_invalid)

# Define missing values
MISSING_VALUES = {'', '.', 'NA', 'N/A', 'nan', 'NaN', 'NULL', 'null', 'None'}

# Setup logger
logger = logging.getLogger(__name__)


LOG_FORMAT = '%(asctime)s - %(name)s - %(levelname)s - %(message)s'


def _init_worker(level):
    """Logging for worker processes: newer Pythons start them without forking, so
    they do not inherit the parent's configuration and would drop INFO messages"""
    logging.basicConfig(level=level, format=LOG_FORMAT, handlers=[logging.StreamHandler(sys.stderr)],
                        force=True)


def match_gwas_to_reference(gwas, bim, phenocode):
    """GWAS SNPs with the reference panel's id (see snp_matching.match_to_reference).

    P-values carry no direction, so neither an allele swap nor a strand flip
    changes them
    """
    merged = match_to_reference(gwas, bim, phenocode)
    out = merged.loc[merged["ref_id"].notna(), ["ref_id", "p"]].rename(columns={"ref_id": "snpid"})
    dups = out.duplicated("snpid")
    if dups.any():
        # Two GWAS rows can describe the same reference variant (e.g. a strand
        # duplicate); keep the first, as MAGMA would only use one anyway
        logger.warning(f"{phenocode}: {int(dups.sum())} GWAS rows map to an already used "
                       f"reference SNP and were dropped")
        out = out[~dups]
    return out


def convert_to_magma_pval(file_path,
                          phenocode,
                          chr_idx, pos_idx, ref_idx, alt_idx,
                          pval_idx, pval_neglog10, sep, bim_path=None, max_invalid=0.01):
    """
    Convert a single GWAS summary statistics file into a MAGMA --pval file.
    Always writes into the current working directory (CWD).
    Outputs only SNPID and P-value. With a reference .bim, SNPID is the
    reference panel's own id for the variant (see match_to_reference);
    without one it is CHR:POS:REF:ALT built from the given columns.
    Columns are found by header name; the *_idx (0-based, None = unset) are the
    fallback for headers that are not recognised
    """
    logger.info(f"Processing {phenocode}: {file_path}")
    norm_filepath = os.path.join(os.getcwd(), str(phenocode) + ".pval")

    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Input file not found: {file_path}")

    header = pd.read_csv(file_path, sep=sep, nrows=0).columns
    headers = [h.strip().lower() for h in header]

    def detect(aliases, idx, what, param):
        found = find_column(headers, aliases, what, idx)
        if found is not None:
            logger.info(f"Auto-detected {what} column '{header[found]}' at index {found}")
            return found
        if idx is None:
            raise SystemExit(f"ERROR: {file_path}: no {what} column found in the header "
                             f"{list(header)}; set --{param} (1-based column number).")
        if not 0 <= idx < len(header):
            raise SystemExit(f"ERROR: --{param} {idx + 1} is outside the {len(header)} columns of {file_path}.")
        logger.info(f"Using {what} column '{header[idx]}' at index {idx} from --{param}")
        return idx

    chr_idx = detect(CHR_ALIASES, chr_idx, "chromosome", "chr_col")
    pos_idx = detect(POS_ALIASES, pos_idx, "position", "pos_col")
    ref_idx = detect(REF_ALIASES, ref_idx, "reference allele", "ref_col")
    alt_idx = detect(ALT_ALIASES, alt_idx, "alternate allele", "alt_col")
    pval_idx = detect(PVAL_ALIASES, pval_idx, "p-value", "norm_pval_col")

    logger.info(f"Using column indices: CHR={chr_idx}, POS={pos_idx}, REF={ref_idx}, ALT={alt_idx}, PVAL={pval_idx}")
    idx = [chr_idx, pos_idx, ref_idx, alt_idx, pval_idx]
    if len(set(idx)) < len(idx):
        raise SystemExit(f"ERROR: {file_path}: one column is used for two fields "
                         f"(CHR, POS, REF, ALT, P = {[header[i] for i in idx]}); set the column options.")

    gwas = pd.read_csv(file_path, sep=sep, usecols=idx, dtype=str, keep_default_na=False)
    col = header
    pos, pos_missing, pos_nonnum = parse_numbers(gwas[col[pos_idx]], MISSING_VALUES)
    p, p_missing, p_nonnum = parse_numbers(gwas[col[pval_idx]], MISSING_VALUES)
    df = pd.DataFrame({
        "chr": clean_chr(gwas[col[chr_idx]]),
        "pos": pos,
        "a2":  gwas[col[ref_idx]].str.strip().str.upper(),
        "a1":  gwas[col[alt_idx]].str.strip().str.upper(),
        "p":   p,
    })
    chr_missing = gwas[col[chr_idx]].str.strip().isin(MISSING_VALUES)
    del gwas
    total = len(df)
    if pval_neglog10:
        p_bad = ~np.isfinite(df["p"]) | (df["p"] < 0)
    else:
        p_bad = pvalue_invalid(df["p"])
    rows = RowFilter(phenocode)
    df = rows.apply(df,
                    missing={"chromosome": chr_missing, "position": pos_missing,
                             "allele": df["a1"].isin(MISSING_VALUES) | df["a2"].isin(MISSING_VALUES),
                             "p-value": p_missing},
                    invalid={"position not numeric": pos_nonnum,
                             "position not a positive whole number": position_invalid(df["pos"]),
                             "p-value not numeric": p_nonnum,
                             "p-value not finite or outside [0, 1]": p_bad})
    rows.report(max_invalid)
    df["pos"] = df["pos"].astype("int64")
    if pval_neglog10:
        # Convert -log10(p) to p-value
        df["p"] = 10 ** (-df["p"])

    # CHR:POS:REF:ALT from the given columns
    df["snpid"] = df["chr"] + ":" + df["pos"].astype(str) + ":" + df["a2"] + ":" + df["a1"]

    if bim_path:
        out = match_gwas_to_reference(df, load_reference(bim_path), phenocode)
    else:
        logger.warning(f"{phenocode}: no reference .bim given; ids are CHR:POS:REF:ALT from the "
                       f"input columns and only match the reference where that order agrees")
        out = df[["snpid", "p"]]
    if out.empty:
        raise SystemExit(f"ERROR: {phenocode}: no variant of {file_path} matched the reference "
                         f"{bim_path}; check the genome build and the detected columns above.")

    out.to_csv(norm_filepath, sep="\t", index=False, header=["SNP", "P"])
    logger.info(f"{phenocode}: Completed - read {total} variants, wrote {len(out)}")
    return norm_filepath


def main():
    parser = argparse.ArgumentParser(description="Convert GWAS summary statistics into MAGMA / PascalX / baseline GWAS files")
    parser.add_argument("--input-files", required=True, help="TSV with two columns: <phenocode> <gwas_file>")
    parser.add_argument("--max-workers", type=int, default=4, help="Maximum number of parallel workers")
    for field, what in [("chr", "chromosome"), ("pos", "position"), ("ref", "reference allele"),
                        ("alt", "alternate allele"), ("pval", "p-value")]:
        parser.add_argument(f"--{field}-col", type=int, default=None,
                            help=f"1-based {what} column, used only when its header is not recognised")
    parser.add_argument("--sep", type=str, required=True)
    parser.add_argument("--max-invalid-fraction", type=float, default=0.01,
                        help="Stop when more than this share of rows has invalid values [0.01]")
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
        format=LOG_FORMAT,
        handlers=[
            logging.StreamHandler(sys.stderr)
        ],
        force=True
    )
    
    logger.info("Starting MAGMA/PascalX/baseline GWAS conversion...")
    logger.info(f"Reading input files from: {args.input_files}")
    
    input_files_dt = pd.read_csv(args.input_files, header=None, names=["phenocode", "file_path"], sep="\t")
    logger.info(f"Loaded {len(input_files_dt)} files to convert")
    logger.info(f"Files: {input_files_dt.to_dict('records')}")
    
    logger.info(f"Submitting {len(input_files_dt)} tasks to executor...")
    
    with ProcessPoolExecutor(max_workers=args.max_workers, initializer=_init_worker,
                             initargs=(getattr(logging, args.log_level),)) as executor:
        futures = []
        for idx, row in input_files_dt.iterrows():
            logger.info(f"Submitting task for {row['phenocode']}: {row['file_path']}")
            future = executor.submit(
                convert_to_magma_pval,
                row['file_path'], 
                row['phenocode'], 
                *[c - 1 if c is not None else None   # 0-based
                  for c in (args.chr_col, args.pos_col, args.ref_col, args.alt_col, args.pval_col)],
                args.pval_neglog10,
                sep,
                args.bim,
                args.max_invalid_fraction
            )
            futures.append(future)
        
        logger.info(f"Submitted {len(futures)} tasks, waiting for completion...")
        
        for future in as_completed(futures):
            try:
                pval_file = future.result()
                logger.info(f"Successfully generated {pval_file}")
            except Exception as e:
                logger.error(f"Failed to process file: {e}", exc_info=True)
                exit(1)


if __name__ == "__main__":
    main()
