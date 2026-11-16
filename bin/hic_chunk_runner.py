#!/usr/bin/env python3
"""
Chunks a large Hi-C BEDPE/mcool file and runs hic_mapping.py on each chunk,
then merges the per-chunk PKL results into a single output PKL. With
--regions-output it also (or, without --output-path, only) collects the Hi-C
regions each gene is linked to, for the report's locus plot
"""

import argparse
import gzip
import pickle
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

from hic_utils import hic_file_format, merge_gene_regions


def xopen(path):
    """Text handle, gzip or plain"""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--hic-path", required=True)
    p.add_argument("--bim-path", default=None, help="Needed with --output-path")
    p.add_argument("--gtf-path", required=True)
    p.add_argument("--output-path", default=None, help="Gene -> SNP pickle")
    p.add_argument("--regions-output", default=None,
                   help="TSV of the regions each gene is linked to (gene_id, chrom, start, end)")
    p.add_argument("--chunk-size", type=int, default=1_000_000)
    # Column indices for BEDPE
    p.add_argument("--hic-chrom1-col", required=True)
    p.add_argument("--hic-start1-col", required=True)
    p.add_argument("--hic-end1-col", required=True)
    p.add_argument("--hic-chrom2-col", required=True)
    p.add_argument("--hic-start2-col", required=True)
    p.add_argument("--hic-end2-col", required=True)
    # Optional filters
    p.add_argument("--hic-score-col", default=None)
    p.add_argument("--min-hic-score", default=None)
    p.add_argument("--max-interaction-distance", default=None)
    p.add_argument("--promoter-upstream", default=None)
    p.add_argument("--promoter-downstream", default=None)
    p.add_argument("--anchor", default=None, help="promoter (default), exon or both")
    p.add_argument("--hic-resolution", default=None)
    return p.parse_args()


def build_hic_mapping_cmd(args, chunk_file: str, chunk_pkl: str | None, chunk_regions: str | None) -> list:
    hic_mapping_script = str(Path(__file__).resolve().parent / "hic_mapping.py")
    cmd = [
        sys.executable,
        hic_mapping_script,
        "--coding-genes-path", args.gtf_path,
        "--hic-path", chunk_file,
        "--hic-chrom1-col", args.hic_chrom1_col,
        "--hic-start1-col", args.hic_start1_col,
        "--hic-end1-col", args.hic_end1_col,
        "--hic-chrom2-col", args.hic_chrom2_col,
        "--hic-start2-col", args.hic_start2_col,
        "--hic-end2-col", args.hic_end2_col,
    ]
    if chunk_pkl:
        cmd += ["--bim-path", args.bim_path, "--output-path", chunk_pkl]
    if chunk_regions:
        cmd += ["--regions-output", chunk_regions]
    if args.hic_score_col:
        cmd += ["--hic-score-col", args.hic_score_col]
    if args.min_hic_score:
        cmd += ["--min-hic-score", args.min_hic_score]
    if args.max_interaction_distance:
        cmd += ["--max-interaction-distance", args.max_interaction_distance]
    if args.promoter_upstream:
        cmd += ["--promoter-upstream", args.promoter_upstream]
    if args.promoter_downstream:
        cmd += ["--promoter-downstream", args.promoter_downstream]
    if args.hic_resolution:
        cmd += ["--hic-resolution", args.hic_resolution]
    if args.anchor:
        cmd += ["--anchor", args.anchor]
    return cmd


def main():
    args = parse_args()
    if not (args.output_path or args.regions_output):
        sys.exit("ERROR: give --output-path, --regions-output or both")
    if args.output_path and not args.bim_path:
        sys.exit("ERROR: --output-path needs --bim-path")
    chunks_results, chunk_regions = [], []

    def run_part(i, part_file):
        chunk_pkl = f"chunk_{i}.pkl" if args.output_path else None
        regions_tsv = f"chunk_{i}.regions.tsv" if args.regions_output else None
        subprocess.run(build_hic_mapping_cmd(args, part_file, chunk_pkl, regions_tsv), check=True)
        if chunk_pkl:
            with open(chunk_pkl, "rb") as f:
                chunks_results.append(pickle.load(f))
        if regions_tsv:
            chunk_regions.append(pd.read_csv(regions_tsv, sep="\t", dtype={"chrom": str}))

    if hic_file_format(args.hic_path) != "bedpe":
        # .cool / .mcool: binary, read by cooler in one go
        run_part(0, args.hic_path)
    else:
        # Header line: its start1 field is no number
        with xopen(args.hic_path) as f:
            first_line = f.readline().strip().split()
        try:
            int(first_line[int(args.hic_start1_col)])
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


if __name__ == "__main__":
    main()
