#!/usr/bin/env python3
import argparse
import numpy as np
import pandas as pd
from scipy.stats import norm


def parse_annot(annot_file):
    gene_snps = {}
    gene_pos = {}
    with open(annot_file) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 2:
                continue
            gene_id = fields[0]
            pos_str = fields[1]
            snps = set(fields[2:]) if len(fields) > 2 else set()
            parts = pos_str.split(':')
            if len(parts) == 3:
                gene_pos[gene_id] = (parts[0], int(parts[1]), int(parts[2]))
            gene_snps[gene_id] = snps
    return gene_snps, gene_pos


def main():
    parser = argparse.ArgumentParser(description="Mean SNP p-value baseline gene score")
    parser.add_argument('--pval-file', required=True, help='TSV with SNP and P columns')
    parser.add_argument('--annot-file', required=True, help='Gene annotation file (gene -> SNPs)')
    parser.add_argument('--outfile', required=True, help='Output file prefix (without .genes.out)')
    parser.add_argument('--num-samples', type=int, default=0, help='Number of GWAS samples (written to N column)')
    args = parser.parse_args()

    gene_snps, gene_pos = parse_annot(args.annot_file)

    pvals = pd.read_csv(args.pval_file, sep='\t', usecols=['SNP', 'P'])
    pval_dict = dict(zip(pvals['SNP'], pvals['P']))

    rows = []
    for gene_id, snps in gene_snps.items():
        if gene_id not in gene_pos:
            continue
        chr_, start, stop = gene_pos[gene_id]
        matched = [pval_dict[s] for s in snps if s in pval_dict]
        if not matched:
            continue

        mean_p = float(np.mean(matched))
        # clamp before ppf to avoid -inf / inf
        mean_p_clamped = min(max(mean_p, 1e-300), 1.0 - 1e-15)
        zstat = float(-norm.ppf(mean_p_clamped))

        rows.append({
            'GENE':   gene_id,
            'CHR':    chr_,
            'START':  start,
            'STOP':   stop,
            'NSNPS':  len(matched),
            'NPARAM': len(matched),
            'N':      args.num_samples,
            'ZSTAT':  round(zstat, 5),
            'P':      mean_p,
        })

    df = pd.DataFrame(rows, columns=['GENE', 'CHR', 'START', 'STOP', 'NSNPS', 'NPARAM', 'N', 'ZSTAT', 'P'])
    df.to_csv(f"{args.outfile}.genes.out", sep='\t', index=False)
    print(f"Wrote {len(df)} gene scores to {args.outfile}.genes.out")


if __name__ == '__main__':
    main()
