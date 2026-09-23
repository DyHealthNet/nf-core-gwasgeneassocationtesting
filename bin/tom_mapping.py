#!/usr/bin/env python3
"""Build the nMAGMA co-expression ("TOM") SNP-to-gene annotation.

This is nMAGMA's "Create TOM annotate files" step (Main_script.txt, Step 2),
ported from R. The idea: genes that are strongly co-expressed in a tissue
(topological overlap >= threshold) are treated as regulatory partners, so the
eQTL SNPs of one gene are also assigned to the other.

For every significant gene pair (g1, g2) in which at least one gene has eQTL
SNPs, nMAGMA assigns the *union* of both genes' eQTL SNPs to *both* genes. A
gene without eQTLs therefore gains its partner's, which is the whole point of
the network expansion.

Output is the same ``{gene_id: set(variant_id)}`` pickle the positional / eQTL /
Hi-C mapping steps emit, so MERGE unions it with the others like any other
mapping strategy.

Gene ids: the TOM pairs come from the expression matrix and are usually gene
SYMBOLS, whereas the rest of the pipeline is keyed by Ensembl gene id. Symbols
are resolved against the GENCODE GTF; ids that already look like Ensembl ids are
passed through unchanged.
"""
import argparse
import pickle
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G\d+")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-t", "--tom-pairs", type=Path, required=True,
                        help="Significant gene pairs from calculate_TOM.py "
                             "(columns gene1_name, gene2_name, tom_val).")
    parser.add_argument("-e", "--eqtl-pkl", type=Path, required=True,
                        help="eQTL mapping pickle ({gene_id: set(variant_id)}) whose SNPs are "
                             "propagated across co-expressed pairs.")
    parser.add_argument("-g", "--gencode", type=Path, required=True,
                        help="GENCODE GTF, used to resolve gene symbols to Ensembl gene ids.")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="Output pickle path.")
    parser.add_argument("--threshold", type=float, default=None,
                        help="Optional extra TOM cutoff applied to the pairs file, so a stricter "
                             "threshold can be used without recomputing the TOM.")
    return parser.parse_args()


def build_symbol_map(gencode_path):
    """gene symbol -> [ensembl gene ids] from a GENCODE GTF ('gene' features)."""
    symbol_to_ids = defaultdict(list)
    known_ids = set()
    with open(gencode_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = fields[8]
            gid = re.search(r'gene_id "([^"]+)"', attrs)
            gname = re.search(r'gene_name "([^"]+)"', attrs)
            if not gid:
                continue
            gene_id = gid.group(1).split(".", 1)[0]
            known_ids.add(gene_id)
            if gname:
                symbol_to_ids[gname.group(1)].append(gene_id)
    return symbol_to_ids, known_ids


def main():
    args = parse_args()

    symbol_to_ids, known_ids = build_symbol_map(args.gencode)
    print(f"Loaded {len(known_ids)} Ensembl gene ids and {len(symbol_to_ids)} symbols from {args.gencode}")

    with open(args.eqtl_pkl, "rb") as fh:
        eqtl = pickle.load(fh)
    print(f"Loaded eQTL mapping for {len(eqtl)} genes from {args.eqtl_pkl}")

    pairs = pd.read_csv(args.tom_pairs, sep="\t")
    print(f"Loaded {len(pairs)} co-expressed gene pairs from {args.tom_pairs}")
    if args.threshold is not None:
        before = len(pairs)
        pairs = pairs[pairs["tom_val"] >= args.threshold]
        print(f"Applied TOM >= {args.threshold}: {before} -> {len(pairs)} pairs")

    unresolved = set()
    ambiguous = 0

    def resolve(name):
        """Gene name from the expression matrix -> list of Ensembl gene ids."""
        nonlocal ambiguous
        name = str(name)
        base = name.split(".", 1)[0]
        if ENSEMBL_RE.match(base):
            return [base]
        ids = symbol_to_ids.get(name)
        if not ids:
            unresolved.add(name)
            return []
        if len(ids) > 1:
            ambiguous += 1
        return ids

    # nMAGMA keeps only pairs where at least one gene actually has eQTL SNPs,
    # then gives the union of both genes' SNPs to both genes.
    gene_to_snps = defaultdict(set)
    used_pairs = 0
    for g1_name, g2_name in zip(pairs["gene1_name"], pairs["gene2_name"]):
        g1_ids = resolve(g1_name)
        g2_ids = resolve(g2_name)
        if not g1_ids or not g2_ids:
            continue

        combined = set()
        for gid in g1_ids:
            combined |= eqtl.get(gid, set())
        for gid in g2_ids:
            combined |= eqtl.get(gid, set())
        if not combined:
            continue  # neither gene has eQTLs — nothing to propagate

        used_pairs += 1
        for gid in g1_ids:
            gene_to_snps[gid] |= combined
        for gid in g2_ids:
            gene_to_snps[gid] |= combined

    if unresolved:
        preview = ", ".join(sorted(unresolved)[:5])
        print(f"  Warning: {len(unresolved)} gene name(s) could not be resolved against the GTF "
              f"and were skipped (e.g. {preview})")
    if ambiguous:
        print(f"  Note: {ambiguous} pair entries used a symbol mapping to multiple Ensembl ids; "
              f"all matching ids were expanded")

    n_expanded = sum(1 for g in gene_to_snps if g not in eqtl or not eqtl[g])
    print(f"Pairs contributing SNPs: {used_pairs}")
    print(f"Genes in TOM annotation: {len(gene_to_snps)} "
          f"({n_expanded} of them have no eQTLs of their own and are purely network-expanded)")

    if not gene_to_snps:
        print("  Warning: TOM annotation is empty — no co-expressed pair had any eQTL SNP. "
              "Check that the eQTL tissue and the expression matrix use compatible gene ids.",
              file=sys.stderr)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "wb") as fh:
        pickle.dump(dict(gene_to_snps), fh, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"[INFO] Saved TOM mapping to {args.output}")


if __name__ == "__main__":
    main()
