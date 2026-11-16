#!/usr/bin/env python3
import argparse
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2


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


def clamp_p(p):
    return min(max(p, 1e-300), 1.0 - 1e-15)


# --- baseline methods: each takes a list of SNP p-values, returns (p_gene, zstat) ---

def score_meanp(pvals):
    """Naive mean of raw p-values. Not a calibrated p-value, kept for backward compat"""
    p_gene = float(np.mean(pvals))
    zstat = float(-norm.ppf(clamp_p(p_gene)))
    return p_gene, zstat


def score_minp(pvals):
    """Sidak-corrected minimum p-value. Assumes independent SNPs"""
    n = len(pvals)
    p_min = clamp_p(min(pvals))
    # 1-(1-p)^n without cancellation for tiny p
    p_gene = clamp_p(float(-np.expm1(n * np.log1p(-p_min))))
    zstat = float(-norm.ppf(p_gene))
    return float(p_gene), zstat


def score_fisher(pvals):
    """Fisher's combined test: -2*sum(log(p)) ~ chi2(2n) under H0/independence"""
    n = len(pvals)
    stat = -2.0 * sum(np.log(clamp_p(p)) for p in pvals)
    p_gene = clamp_p(float(chi2.sf(stat, df=2 * n)))
    zstat = float(-norm.ppf(p_gene))
    return p_gene, zstat


def score_meanchi2(pvals):
    """MAGMA-lite: mean of squared Z per SNP, no LD correction.
    Sum of n iid 1-df chi2 ~ chi2(n), so mean*n ~ chi2(n)"""
    n = len(pvals)
    # chi2(1) quantile from the upper tail, stable for tiny p
    chi2_vals = [float(chi2.isf(clamp_p(p), df=1)) for p in pvals]
    stat = sum(chi2_vals)  # ~ chi2(n) under independence
    p_gene = clamp_p(float(chi2.sf(stat, df=n)))
    zstat = float(-norm.ppf(p_gene))
    return p_gene, zstat


METHODS = {
    'meanchi2': score_meanchi2,
    'fisher': score_fisher,
    'minp': score_minp,
    'meanp': score_meanp,
}


def main():
    parser = argparse.ArgumentParser(description="Baseline SNP-p-value gene scores")
    parser.add_argument('--pval-file', required=True, help='TSV with SNP and P columns')
    parser.add_argument('--annot-file', required=True, help='Gene annotation file (gene -> SNPs)')
    parser.add_argument('--outfile', required=True, help='Output file prefix (without .genes.out)')
    parser.add_argument('--num-samples', type=int, default=0, help='Number of GWAS samples (written to N column)')
    parser.add_argument('--method', choices=METHODS.keys(), default='meanchi2', help='Gene scoring baseline (default: meanchi2, MAGMA-lite mean-chi2 without LD correction)')
    args = parser.parse_args()

    score_fn = METHODS[args.method]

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

        p_gene, zstat = score_fn(matched)

        rows.append({
            'GENE':   gene_id,
            'CHR':    chr_,
            'START':  start,
            'STOP':   stop,
            'NSNPS':  len(matched),
            'NPARAM': len(matched),
            'N':      args.num_samples,
            'ZSTAT':  round(zstat, 5),
            'P':      p_gene,
        })

    df = pd.DataFrame(rows, columns=['GENE', 'CHR', 'START', 'STOP', 'NSNPS', 'NPARAM', 'N', 'ZSTAT', 'P'])
    df.to_csv(f"{args.outfile}.genes.out", sep='\t', index=False)
    print(f"Wrote {len(df)} gene scores to {args.outfile}.genes.out (method={args.method})")


if __name__ == '__main__':
    main()
