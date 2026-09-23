#!/usr/bin/env python3
import argparse
import os
import sys
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import logging

# Define missing values
MISSING_VALUES = {'', '.', 'NA', 'N/A', 'nan', 'NaN', 'NULL', 'null', 'None'}

# Setup logger
logger = logging.getLogger(__name__)


def process_and_normalize(file_path,
                          phenocode,
                          chr_idx, pos_idx, ref_idx, alt_idx,
                          pval_idx, pval_neglog10, sep):
    """
    Normalize a single GWAS summary statistics file.
    Always writes into the current working directory (CWD).
    Outputs only SNPID (CHR:POS:REF:ALT) and P-value.
    """
    logger.info(f"Processing {phenocode}: {file_path}")
    
    # Build normalized filename
    norm_filepath = os.path.join(os.getcwd(), str(phenocode) + ".tsv")
    
    # Check if input file exists
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"Input file not found: {file_path}")
    
    # Determine if file is gzipped
    is_gzipped = file_path.endswith('.gz')
    
    logger.info(f"Opening file: {file_path} (gzipped: {is_gzipped})")
    
    # Open input file
    if is_gzipped:
        input_file = gzip.open(file_path, 'rt')
    else:
        input_file = open(file_path, 'r')
    
    try:
        # Check header line for column names
        header = input_file.readline()
        headers = [h.strip().lower() for h in header.strip().split(sep)]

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
        logger.info(f"Starting to process variants...")
        
        # Open output file
        with open(norm_filepath, 'w') as outfile:
            # Write header
            outfile.write("SNP\tP\n")
            
            # Process variants line by line
            total_variants = 0
            written_variants = 0
            skipped_variants = 0
            
            for line in input_file:
                total_variants += 1
                fields = line.strip().split(sep)
            
                # Extract values
                chrom = fields[chr_idx]
                pos = fields[pos_idx]
                ref = str(fields[ref_idx]).strip().upper()
                alt = str(fields[alt_idx]).strip().upper()
                pval = fields[pval_idx]                
            
                try:
                    # Validate chromosome and position
                    chrom_clean = str(chrom).replace('chr', '')
                    
                    # Convert p-value if needed
                    pval_float = float(pval)
                    if pval_neglog10:
                        # Convert -log10(p) to p-value
                        pval_float = 10 ** (-pval_float)
                    
                    # Create SNPID
                    snpid = f"{chrom_clean}:{pos}:{ref}:{alt}"
                    
                    # Write output
                    outfile.write(f"{snpid}\t{pval_float}\n")
                    written_variants += 1
                    
                except (ValueError, TypeError):
                    logger.error(f"Invalid values for variant: CHR={chrom}, POS={pos}, REF={ref}, ALT={alt}, PVAL={pval}")
                    # Skip variants with invalid values
                    skipped_variants += 1
                    continue
                
                # Log progress every 100,000 variants
                if total_variants % 100000 == 0:
                    logger.info(f"{phenocode}: Processed {total_variants} variants, wrote {written_variants}, skipped {skipped_variants}")
            
            logger.info(f"{phenocode}: Completed - Processed {total_variants} variants, wrote {written_variants}, skipped {skipped_variants}")
    
    finally:
        input_file.close()
    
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
                sep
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