#!/usr/bin/env python3
"""Hi-C SNP-to-gene mapping (H-MAGMA, Python translation of the R script).

Called by the SNP2GENE_HIC module, once per Hi-C mapping. Writes to the current
directory (the Nextflow task directory):

  --output-path     gene -> SNP pickle {gene_id: sorted SNP ids}, read by SNP2GENE_MERGE
  --regions-output  TSV of the Hi-C regions each gene is linked to (gene_id, chrom,
                    start, end), for the report's track plot

A SNP is linked to a gene when it lies in one anchor of a Hi-C interaction whose other
anchor overlaps the gene's promoter (or exons, --anchor). Helpers are in hic_utils.py.

Steps:
  1  Hi-C file -> chunks: a BEDPE is read --chunk-size interactions at a time, a .cool /
     .mcool (binary, read by cooler) is one chunk
  2  per chunk, in its own Python process (frees the chunk's memory when it ends):
     anchors (GTF) + Hi-C interactions [+ panel .bim] -> chunk regions [+ chunk pickle]
     (this script with --chunk-worker)
  3  chunk results -> --regions-output, --output-path

Usage:
  snp2gene_hic.py --hic-path brain.bedpe.gz --gtf-path genes.gtf --bim-path EUR.bim \\
      --output-path hic_x.pkl --regions-output hic_x.regions.tsv \\
      --hic-chrom1-col 0 --hic-start1-col 1 --hic-end1-col 2 \\
      --hic-chrom2-col 3 --hic-start2-col 4 --hic-end2-col 5 \\
      [--hic-score-col 6 --min-hic-score 2] [--max-interaction-distance 1000000] \\
      [--promoter-upstream 2000 --promoter-downstream 0] [--anchor promoter|exon|both] \\
      [--hic-resolution 10000]
"""
import argparse
import gzip
import pickle
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

from hic_utils import (HIC_ANCHORS, build_promoter_trees, build_snp_points,
                       from_coding_genes_txt_get_genes_and_promoters, generate_annotation,
                       gtf_to_anchors, hic_file_format, map_hic_to_gene_regions,
                       map_hic_to_genes_and_snps, merge_gene_regions, read_hic, read_SNP_bim)


def xopen(path):
    """Text handle, gzip or plain"""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


# =============================================================================
# STEP 2  One chunk -> chunk regions [+ chunk pickle]   (--chunk-worker)
# =============================================================================
def map_chunk(args):
    print("Starting H-MAGMA annotation generation...", flush=True)

    # 2a) Anchor regions (promoters, exons or both)
    if str(args.gtf_path).endswith((".gtf", ".gtf.gz")):
        promoter_df = gtf_to_anchors(args.gtf_path, args.anchor, args.promoter_upstream,
                                     args.promoter_downstream, include_pseudogenes=False)
    else:
        if args.anchor != "promoter":
            raise ValueError("Exon anchors need a GTF (--gtf-path *.gtf); a coding genes TXT has no exons")
        promoter_df, _genes = from_coding_genes_txt_get_genes_and_promoters(
            args.gtf_path, None, args.promoter_upstream, args.promoter_downstream)
    print(f"Read {len(promoter_df)} {args.anchor} anchor regions", flush=True)
    promoter_trees = build_promoter_trees(promoter_df)
    print("Built promoter interval trees", flush=True)

    # 2b) Hi-C interactions
    hic_columns = {"chrom1": args.hic_chrom1_col, "start1": args.hic_start1_col, "end1": args.hic_end1_col,
                   "chrom2": args.hic_chrom2_col, "start2": args.hic_start2_col, "end2": args.hic_end2_col}
    if args.hic_score_col is not None:
        hic_columns["score"] = args.hic_score_col
    hic_df = read_hic(Path(args.hic_path), resolution=args.hic_resolution, bedpe_column_indexes=hic_columns,
                      max_interaction_distance=args.max_interaction_distance, min_hic_score=args.min_hic_score)
    print(f"Read {len(hic_df)} Hi-C interactions", flush=True)
    print(hic_df.head(), flush=True)

    # 2c) Regions each gene is linked to
    if args.regions_output:
        regions = merge_gene_regions(map_hic_to_gene_regions(hic_df, promoter_trees))
        regions.to_csv(args.regions_output, sep="\t", index=False)
        print(f"Wrote {len(regions)} linked regions", flush=True)
    if not args.output_path:
        return

    # 2d) Panel SNPs -> SNP-gene pairs -> pickle
    snp_df = read_SNP_bim(args.bim_path)
    print(f"Read {len(snp_df)} SNPs from BIM file", flush=True)
    snp_points = build_snp_points(snp_df)
    print("Built SNP points", flush=True)
    snp_gene_df = map_hic_to_genes_and_snps(hic_df, promoter_trees, snp_points)
    print(f"Mapped to {len(snp_gene_df)} SNP-gene pairs", flush=True)
    generate_annotation(snp_gene_df, args.output_path)
    print("HIC-Mapping Done", flush=True)


def chunk_cmd(args, chunk_file, chunk_pkl, chunk_regions):
    """This script with --chunk-worker on one chunk, same options"""
    cmd = [sys.executable, str(Path(__file__).resolve()), "--chunk-worker",
           "--hic-path", chunk_file, "--gtf-path", str(args.gtf_path)]
    for opt in ("hic_chrom1_col", "hic_start1_col", "hic_end1_col", "hic_chrom2_col", "hic_start2_col",
                "hic_end2_col", "hic_score_col", "min_hic_score", "max_interaction_distance",
                "promoter_upstream", "promoter_downstream", "hic_resolution", "anchor"):
        value = getattr(args, opt)
        if value is not None:
            cmd += [f"--{opt.replace('_', '-')}", str(value)]
    if chunk_pkl:
        cmd += ["--bim-path", str(args.bim_path), "--output-path", chunk_pkl]
    if chunk_regions:
        cmd += ["--regions-output", chunk_regions]
    return cmd


# =============================================================================
# STEPS 1 + 3  Hi-C file -> chunks -> merged regions and pickle
# =============================================================================
def run_chunks(args):
    chunks_results, chunk_regions = [], []

    def run_part(i, part_file):
        chunk_pkl = f"chunk_{i}.pkl" if args.output_path else None
        regions_tsv = f"chunk_{i}.regions.tsv" if args.regions_output else None
        subprocess.run(chunk_cmd(args, part_file, chunk_pkl, regions_tsv), check=True)
        if chunk_pkl:
            with open(chunk_pkl, "rb") as f:
                chunks_results.append(pickle.load(f))
        if regions_tsv:
            chunk_regions.append(pd.read_csv(regions_tsv, sep="\t", dtype={"chrom": str}))

    # 1) Chunks
    if hic_file_format(args.hic_path) != "bedpe":
        # .cool / .mcool: binary, read by cooler in one go
        run_part(0, args.hic_path)
    else:
        # Header line: its start1 field is no number
        with xopen(args.hic_path) as f:
            first_line = f.readline().strip().split()
        try:
            int(first_line[args.hic_start1_col])
            header_opt = None
        except (ValueError, IndexError):
            header_opt = 0
        # All columns kept, so the --hic-*-col indices apply
        for i, chunk in enumerate(pd.read_csv(args.hic_path, sep=r"\s+", header=header_opt,
                                              dtype=str, chunksize=args.chunk_size)):
            print(f"Processing chunk {i}", flush=True)
            chunk_file = f"chunk_{i}.bedpe"
            chunk.to_csv(chunk_file, sep="\t", index=False, header=False)
            run_part(i, chunk_file)

    # 3) Merge the chunks
    if args.regions_output:
        merge_gene_regions(pd.concat(chunk_regions, ignore_index=True)).to_csv(
            args.regions_output, sep="\t", index=False)
    if not args.output_path:
        return
    merged = defaultdict(set)
    for chunk_res in chunks_results:
        for gene_id, snps in chunk_res.items():
            merged[gene_id].update(snps)
    merged = {k: sorted(v) for k, v in merged.items()}
    with open(args.output_path, "wb") as f:
        pickle.dump(merged, f)


# ---- main --------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hic-path", required=True, help="Hi-C BEDPE (optionally gzipped), .cool or .mcool")
    p.add_argument("--gtf-path", required=True, help="GENCODE GTF (or coding genes TXT, promoter anchors only)")
    p.add_argument("--bim-path", default=None, help="PLINK .bim of the panel; needed with --output-path")
    p.add_argument("--output-path", default=None, help="gene -> SNP pickle")
    p.add_argument("--regions-output", default=None,
                   help="TSV of the regions each gene is linked to (gene_id, chrom, start, end)")
    p.add_argument("--chunk-size", type=int, default=1_000_000, help="BEDPE interactions per chunk")
    # 0-based BEDPE columns
    p.add_argument("--hic-chrom1-col", type=int, default=0)
    p.add_argument("--hic-start1-col", type=int, default=1)
    p.add_argument("--hic-end1-col", type=int, default=2)
    p.add_argument("--hic-chrom2-col", type=int, default=3)
    p.add_argument("--hic-start2-col", type=int, default=4)
    p.add_argument("--hic-end2-col", type=int, default=5)
    p.add_argument("--hic-score-col", type=int, default=None)
    # Filters and anchors
    p.add_argument("--min-hic-score", type=float, default=None, help="minimum interaction score")
    p.add_argument("--max-interaction-distance", type=int, default=None,
                   help="maximum distance between the two anchors (bp)")
    p.add_argument("--promoter-upstream", type=int, default=2000, help="bp upstream of the TSS [2000]")
    p.add_argument("--promoter-downstream", type=int, default=0, help="bp downstream of the TSS [0]")
    p.add_argument("--anchor", choices=HIC_ANCHORS, default="promoter",
                   help="gene regions the Hi-C anchor must overlap: promoter, exon or both (H-MAGMA uses both)")
    p.add_argument("--hic-resolution", type=int, default=None, help="resolution for .mcool files (bp)")
    p.add_argument("--chunk-worker", action="store_true", help=argparse.SUPPRESS)
    return p.parse_args()


def main():
    args = parse_args()
    if not (args.output_path or args.regions_output):
        sys.exit("ERROR: give --output-path, --regions-output or both")
    if args.output_path and not args.bim_path:
        sys.exit("ERROR: --output-path needs --bim-path")
    if args.chunk_worker:
        map_chunk(args)
    else:
        run_chunks(args)


if __name__ == "__main__":
    main()
