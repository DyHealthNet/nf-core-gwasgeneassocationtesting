#!/usr/bin/env python3
"""Score genes with PascalX and write the result in MAGMA ``.genes.out`` format.

PascalX aggregates SNP p-values to a gene-level p-value while accounting for LD
from a reference panel. It performs its own (window based) SNP-to-gene assignment,
so it does not consume the SNP-to-gene ``.annot`` file used by MAGMA / the
baseline. To keep every gene-scoring method interchangeable for the downstream
MultiQC / summary steps, the output is rewritten to the MAGMA column layout:

    GENE  CHR  START  STOP  NSNPS  NPARAM  N  ZSTAT  P

NSNPS comes from PascalX's scoring result; NPARAM is unavailable and is written
as 0. ZSTAT is derived from P.
"""
import argparse
import multiprocessing
import os
import tempfile

# Pin the numeric backends to a single thread BEFORE numpy/scipy import them.
# PascalX parallelises across genes with its own worker processes; if each worker
# also lets OpenBLAS/MKL grab every core, the threads oversubscribe the node and
# CPU time explodes while wall time barely improves. One BLAS thread per worker +
# one worker per core (--parallel) is the correct layout. Only set defaults so an
# explicit environment override still wins.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

# PascalX.genescorer creates a cupy CUDA memory pool at IMPORT time (module-level,
# unconditional whenever cupy is installed). With --gpu, the first real cp.* call
# in this parent process leaves an initialized CUDA context that the default
# 'fork' start method then copies into every worker score_all(parallel=...)
# spawns via mp.Pool(...). CUDA contexts are documented as unsafe to inherit
# across fork(); forked workers can silently deadlock instead of erroring.
# 'spawn' gives each worker a fresh interpreter (and fresh CUDA context) — the
# standard fix (same reasoning as torch.multiprocessing defaulting to spawn for
# CUDA). It is applied in main() for --gpu runs only: CPU runs keep the default
# 'fork', whose copy-on-write sharing lets every worker read the large SNP-gene
# mapping without holding its own copy.

import pandas as pd
from scipy.stats import norm

from PascalX import genescorer


def parse_args():
    parser = argparse.ArgumentParser(description="Score genes with PascalX.")
    parser.add_argument("--refpanel-prefix", required=True, help="PascalX reference panel prefix.")
    parser.add_argument("--annotation", required=True, help="Gene annotation TSV (gene_id chr start end strand symbol).")
    parser.add_argument("--gwas", required=True, help="Normalised GWAS TSV with SNP and P columns (with header).")
    parser.add_argument("--out", required=True, help="Output prefix (writes {out}.genes.out).")
    parser.add_argument("--num-samples", type=int, default=0, help="GWAS sample size (written to the N column).")
    parser.add_argument("--maf", type=float, default=0.05, help="Minor allele frequency cutoff.")
    parser.add_argument("--varcutoff", type=float, default=0.99, help="Variance cutoff for the LD approximation.")
    parser.add_argument("--parallel", type=int, default=1, help="Number of parallel workers.")
    parser.add_argument("--gpu", action="store_true", help="Use GPU (cupy) for linear algebra instead of CPU.")
    parser.add_argument("--window", type=int, default=0,
                        help="BP window added around each gene (0 = gene body only). Used when --mapping-annot is not provided.")
    parser.add_argument("--mapping-annot", default=None,
                        help="MAGMA .annot file with explicit SNP-to-gene mapping. "
                             "If omitted, PascalX uses its own window-based mapping.")
    args = parser.parse_args()
    return args


def load_gene_positions(annotation):
    cols = ["gene_id", "chr", "start", "end", "strand", "symbol"]
    ann = pd.read_csv(annotation, sep="\t", header=None, names=cols, dtype=str)
    pos = {}
    for _, r in ann.iterrows():
        pos[r["gene_id"]] = (r["chr"], r["start"], r["end"])
    return pos


def annot_to_mapping(annot_file, out_file):
    """Expand a MAGMA .annot (gene <tab> chr:start:end <tab> snp1 snp2 ...) into the
    one-pair-per-line ``gene_id <tab> snp_id`` format expected by PascalX load_mapping."""
    n = 0
    with open(annot_file) as fin, open(out_file, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            gene = fields[0]
            for snp in fields[2:]:
                if snp:
                    fout.write(f"{gene}\t{snp}\n")
                    n += 1
    return n


def main():
    args = parse_args()
    if args.gpu:
        # CUDA contexts must not be inherited across fork() (see the note at the
        # top of the file). Set before any Pool is created.
        multiprocessing.set_start_method("spawn", force=True)

    scorer = genescorer.chi2sum(window=args.window, varcutoff=args.varcutoff, MAF=args.maf, gpu=args.gpu)
    scorer.load_refpanel(args.refpanel_prefix, parallel=args.parallel)
    scorer.load_genome(args.annotation, cid=0, ccol=1, cstx=2, cetx=3, cs=4, csymb=0, header=False)
    scorer.load_GWAS(args.gwas, rscol=0, pcol=1, header=True, delimiter="\t")

    if args.mapping_annot:
        mapping_file = f"{args.out}.mapping.tsv"
        n_pairs = annot_to_mapping(args.mapping_annot, mapping_file)
        print(f"Loaded {n_pairs} gene-SNP pairs from {args.mapping_annot}")
        scorer.load_mapping(mapping_file, gcol=0, rcol=1, delimiter="\t", header=False)
    else:
        print(f"No external mapping loaded — using PascalX's own window=±{args.window} bp.")

    result = scorer.score_all(parallel=args.parallel, nobar=True)
    snp_counts = {gene: count for gene, _p, count in result[0]}

    with tempfile.NamedTemporaryFile(mode="r", suffix=".txt", delete=False) as tmp:
        tmp_path = tmp.name
    scorer.save_scores(tmp_path)

    scores = pd.read_csv(tmp_path, sep=r"\s+", header=None, names=["GENE", "P"])
    scores = scores.dropna(subset=["P"])

    positions = load_gene_positions(args.annotation)

    rows = []
    for _, r in scores.iterrows():
        gene = r["GENE"]
        if gene not in positions:
            continue
        chr_, start, stop = positions[gene]
        p = float(r["P"])
        p_clamped = min(max(p, 1e-300), 1.0 - 1e-15)
        zstat = float(-norm.ppf(p_clamped))
        rows.append({
            "GENE": gene, "CHR": chr_, "START": start, "STOP": stop,
            "NSNPS": snp_counts[gene], "NPARAM": 0, "N": args.num_samples,
            "ZSTAT": round(zstat, 5), "P": p,
        })

    df = pd.DataFrame(rows, columns=["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"])
    df.to_csv(f"{args.out}.genes.out", sep="\t", index=False)
    print(f"Wrote {len(df)} gene scores to {args.out}.genes.out")


if __name__ == "__main__":
    main()
