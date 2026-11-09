#!/usr/bin/env python3
"""
Chunks a large Hi-C BEDPE/mcool file and runs hic_mapping.py on each chunk,
then merges the per-chunk PKL results into a single output PKL.

Extracted from the inline Python that was previously embedded in the
HIC_MAPPING Nextflow process script.
"""

import argparse
import pickle
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--hic-path", required=True)
    p.add_argument("--bim-path", required=True)
    p.add_argument("--gtf-path", required=True)
    p.add_argument("--output-path", required=True)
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


def build_hic_mapping_cmd(args, chunk_file: str, chunk_pkl: str) -> list:
    hic_mapping_script = str(Path(__file__).resolve().parent / "hic_mapping.py")
    cmd = [
        sys.executable,
        hic_mapping_script,
        "--coding-genes-path", args.gtf_path,
        "--bim-path", args.bim_path,
        "--hic-path", chunk_file,
        "--hic-chrom1-col", args.hic_chrom1_col,
        "--hic-start1-col", args.hic_start1_col,
        "--hic-end1-col", args.hic_end1_col,
        "--hic-chrom2-col", args.hic_chrom2_col,
        "--hic-start2-col", args.hic_start2_col,
        "--hic-end2-col", args.hic_end2_col,
        "--output-path", chunk_pkl,
    ]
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
    col_names = ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "score"]
    chunks_results = []

    # Check if input file has a header
    with open(args.hic_path, "r") as f:
        first_line = f.readline().strip().split()
        try:
            int(first_line[1])
            header_opt = None
        except (ValueError, IndexError):
            header_opt = 0

    for i, chunk in enumerate(
        pd.read_csv(
            args.hic_path,
            sep=r"\s+",
            header=header_opt,
            # a header row plus more names than columns is a ParserError, so
            # name only the columns present (the score column is optional)
            names=col_names[:len(first_line)],
            chunksize=args.chunk_size,
        )
    ):
        print(f"Processing chunk {i}", flush=True)
        chunk_file = f"chunk_{i}.bedpe"
        chunk_pkl = f"chunk_{i}.pkl"
        chunk.to_csv(chunk_file, sep="\t", index=False, header=False)

        cmd = build_hic_mapping_cmd(args, chunk_file, chunk_pkl)
        subprocess.run(cmd, check=True)

        with open(chunk_pkl, "rb") as f:
            chunks_results.append(pickle.load(f))

    merged = defaultdict(set)
    for chunk_res in chunks_results:
        for gene_id, snps in chunk_res.items():
            merged[gene_id].update(snps)

    merged = {k: sorted(v) for k, v in merged.items()}

    with open(args.output_path, "wb") as f:
        pickle.dump(merged, f)


if __name__ == "__main__":
    main()
