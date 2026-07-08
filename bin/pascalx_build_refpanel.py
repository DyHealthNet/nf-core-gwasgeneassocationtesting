#!/usr/bin/env python3
"""Parse per-chromosome ``.tped.gz`` files into a PascalX reference panel.

PascalX expects the genotype reference panel as ``{prefix}.chr{N}.tped.gz`` files
(N = 1..22). The first time a panel is loaded PascalX parses these into a binary
database (``{prefix}.chr{N}.db`` + ``{prefix}.chr{N}.idx.gz``). We do that parsing
once here so the (expensive) conversion is cached as a pipeline output and the
scoring step only has to read the pre-built database.
"""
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
    # set_refpanel parses any missing per-chromosome databases from the tped.gz
    # source files and writes the {prefix}.chr{N}.db / .idx.gz outputs.
    panel.set_refpanel(args.prefix, parallel=args.parallel)
    print(f"Built PascalX reference panel for prefix {args.prefix}")


if __name__ == "__main__":
    main()
