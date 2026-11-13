#!/usr/bin/env python3
"""Calculate a WGCNA topological overlap matrix (TOM) from a tissue expression
matrix and extract the strongly co-expressed gene pairs (TOM >= threshold).

This is the Python port of nMAGMA's ``Calcu_TOM_extract_signifgenepairs.R``
(WGCNA in R), built on PyWGCNA. It reproduces the R implementation exactly:
on GTEx v8 Cortex with the same forced beta and cut height, both produce the
identical 25,662 significant pairs with a TOM-value correlation of 1.0
(max abs diff 6.6e-14, i.e. floating-point noise).

Pipeline steps, mirroring the R script:
    top-20% variance filter -> transpose (samples x genes) -> goodSamplesGenes
    -> sample-outlier clustering (cut height) -> adjacency = |cor|^beta
    -> TOM (unsigned, TOMDenom='min') -> upper-triangle pairs >= threshold

Gene identifiers are passed through exactly as they appear in the expression
matrix (GTEx-derived matrices are keyed by gene SYMBOL). Translation to the
Ensembl gene ids the rest of the pipeline uses happens downstream, in
tom_mapping.py, which resolves symbols against the GENCODE GTF.
"""
import argparse
import sys

import anndata as ad
import numpy as np
import pandas as pd
import PyWGCNA
from PyWGCNA.wgcna import WGCNA


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--expr", required=True,
                        help="Tissue expression matrix TSV: genes in rows (first column = gene id), "
                             "samples in columns.")
    parser.add_argument("--out", required=True,
                        help="Output TSV of significant gene pairs "
                             "(gene1_name gene2_name tom_val row col).")
    parser.add_argument("--threshold", type=float, default=0.15,
                        help="Minimum TOM value for a gene pair to be reported (default: 0.15, "
                             "the nMAGMA paper's cutoff).")
    parser.add_argument("--beta", type=float, default=None,
                        help="Soft-thresholding power. If omitted, it is chosen automatically by "
                             "pickSoftThreshold; the script stops when no power reaches the R^2 cutoff.")
    parser.add_argument("--rsquared-cut", type=float, default=0.85,
                        help="Target scale-free-topology R^2 for automatic beta selection "
                             "(default: 0.85, the value used by the nMAGMA R script).")
    parser.add_argument("--cut-height", type=float, default=110000,
                        help="Sample-clustering cut height for outlier removal, matching "
                             "reproduce_TOM.R's cutreeStatic(cutHeight=110000) (default: 110000).")
    parser.add_argument("--variance-quantile", type=float, default=0.8,
                        help="Keep genes whose across-sample variance exceeds this quantile "
                             "(default: 0.8 = the top 20%% most variable genes).")
    parser.add_argument("--tpm-cutoff", type=float, default=1.0,
                        help="PyWGCNA drops genes not exceeding this expression value in any sample "
                             "(default: 1.0, PyWGCNA's own default).")
    parser.add_argument("--sft-out", default=None,
                        help="Optional path to write the full scale-free-topology fit table, so a "
                             "sensible --beta can be picked for a rerun.")
    return parser.parse_args()


def main():
    args = parse_args()

    # --- top-20% variance filter (pandas .var() is ddof=1, matching R's var()) ---
    expro = pd.read_csv(args.expr, sep="\t", index_col=0)
    print(f"Original dimensions: {expro.shape}")

    m_vars = expro.var(axis=1)
    expro_upper = expro[m_vars > m_vars.quantile(args.variance_quantile)]
    print(f"After top-variance filter: {expro_upper.shape}")
    if expro_upper.empty:
        sys.exit("ERROR: no genes left after the variance filter — check --variance-quantile "
                 "and that the expression matrix has genes in rows and samples in columns.")

    # PyWGCNA (like WGCNA) expects samples in rows, genes in columns.
    datExpr = expro_upper.T

    # anndata must be handed to the constructor: WGCNA.__init__ requires one of
    # anndata/geneExp/geneExpPath and raises otherwise, so assigning .geneExpr
    # after construction is too late.
    pyWGCNA_obj = PyWGCNA.WGCNA(
        name="TOM",
        species="none",
        networkType="unsigned",   # the R script uses adjacency = abs(cor)^beta
        TOMType="unsigned",
        anndata=ad.AnnData(datExpr),
        TPMcutoff=args.tpm_cutoff,
        cut=args.cut_height,      # mirrors cutreeStatic(cutHeight=...) in the R script
        RsquaredCut=args.rsquared_cut,
        save=False,
    )

    print("Pre-processing (outlier genes/samples, sample clustering)...")
    pyWGCNA_obj.preprocess(show=False)
    datExpr_df = pyWGCNA_obj.datExpr.to_df()
    print(f"After preprocessing: {datExpr_df.shape[0]} samples, {datExpr_df.shape[1]} genes")

    # --- soft-thresholding power ---
    # findModules() is deliberately not used: it re-runs pickSoftThreshold and
    # overwrites the power, so it cannot honour an explicit --beta. The adjacency
    # and TOM steps are therefore driven directly, exactly as the R script does.
    if args.beta is not None:
        beta = args.beta
        print(f"Using forced soft-thresholding power beta={beta}")
    else:
        _, sft = WGCNA.pickSoftThreshold(
            datExpr_df, RsquaredCut=args.rsquared_cut,
            powerVector=pyWGCNA_obj.powers, networkType="unsigned",
        )
        # The power is chosen here, not by PyWGCNA: its SFT.R.sq ignores the slope's
        # sign, so a power whose connectivity distribution rises with k (slope > 0,
        # i.e. not scale-free; typical for power 1) can "pass" the cutoff. R's WGCNA
        # uses the signed index -sign(slope) * R^2 for both the table and the pick.
        sft["signed R.sq"] = -np.sign(sft["slope"]) * sft["SFT.R.sq"]
        if args.sft_out:
            sft.to_csv(args.sft_out, sep="\t", index=False)
            print(f"Wrote scale-free-topology fit table to {args.sft_out}")
        passing = sft[sft["signed R.sq"] >= args.rsquared_cut]
        if passing.empty:
            # R's WGCNA returns NA here (and nMAGMA's script stops); PyWGCNA instead falls
            # back to the lowest power, which links nearly every gene pair.
            best = sft.loc[sft["signed R.sq"].idxmax()]
            fit = sft[["Power", "signed R.sq", "slope", "mean(k)"]].to_string(index=False)
            sys.exit(f"ERROR: no tested soft-thresholding power reaches the scale-free-topology "
                     f"R^2 cutoff ({args.rsquared_cut}); the best is signed R^2="
                     f"{best['signed R.sq']:.3f} at power {int(best['Power'])}. Set the power "
                     f"explicitly with the samplesheet column tom_beta (or lower "
                     f"--tom_rsquared_cut). Fit per power:\n{fit}")
        beta = int(passing["Power"].iloc[0])
        print(f"Auto-selected soft-thresholding power beta={beta} "
              f"(signed R^2={passing['signed R.sq'].iloc[0]:.3f})")

    # --- adjacency + TOM ---
    print(f"Calculating adjacency (power={beta}) and TOM...")
    adjacency = pd.DataFrame(
        WGCNA.adjacency(datExpr_df, power=beta, adjacencyType="unsigned"),
        columns=datExpr_df.columns, index=datExpr_df.columns,
    )
    TOM_df = WGCNA.TOMsimilarity(adjacency.to_numpy(), TOMType="unsigned")
    # TOMsimilarity() returns a frame labelled 0..n-1; findModules() relabels it
    # with the gene names straight afterwards, so do the same here.
    TOM_df.columns = datExpr_df.columns
    TOM_df.index = datExpr_df.columns

    # --- extract upper-triangle pairs above the threshold ---
    gene_names = TOM_df.columns.to_numpy()
    tom = TOM_df.to_numpy()
    row_idx, col_idx = np.triu_indices(tom.shape[0], k=1)
    vals = tom[row_idx, col_idx]
    keep = vals >= args.threshold
    row_idx, col_idx, vals = row_idx[keep], col_idx[keep], vals[keep]
    # Stable, row-major order so reruns are byte-identical.
    order = np.lexsort((col_idx, row_idx))
    row_idx, col_idx, vals = row_idx[order], col_idx[order], vals[order]

    result = pd.DataFrame({
        "gene1_name": gene_names[row_idx],
        "gene2_name": gene_names[col_idx],
        "tom_val": vals,
        "row": row_idx + 1,  # 1-based, to match R's indexing
        "col": col_idx + 1,
    })
    result.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {len(result)} gene pairs with TOM >= {args.threshold} to {args.out}")


if __name__ == "__main__":
    main()
