#!/usr/bin/env python3
"""Parse {prefix}.chr{N}.tped.gz into PascalX's .db / .idx.gz once, so scoring only reads them"""
import argparse

from PascalX import refpanel


def parse_args():
    parser = argparse.ArgumentParser(description="Build a PascalX reference panel from tped.gz files.")
    parser.add_argument("--prefix", required=True,
                        help="Reference panel prefix (files named {prefix}.chr{N}.tped.gz).")
    parser.add_argument("--parallel", type=int, default=1, help="Number of parallel workers.")
    return parser.parse_args()


def main():
    args = parse_args()
    panel = refpanel.refpanel()
    panel.set_refpanel(args.prefix, parallel=args.parallel)
    print(f"Built PascalX reference panel for prefix {args.prefix}")


if __name__ == "__main__":
    main()
