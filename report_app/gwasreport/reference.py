"""Reference genes from the literature: read a gene list, compare runs against it.

The comparison is between two runs of the same GWAS and method: a baseline mapping and another one. Genes the
other run calls significant and the baseline does not are "gained", the reverse "lost". Gained genes that are
in the reference count for the other mapping, but only beyond chance: the expected number is the gained genes
times the reference's share of all genes both runs scored.
"""

import argparse
import math
import os
import re
import sys
from pathlib import Path

import pandas as pd

from .stats import significant

# Header names that mark the gene column of a table, in order of preference.
GENE_COLUMNS = ("gene", "symbol", "gene_symbol", "gene_name", "hgnc_symbol", "ensembl", "ensembl_id",
                "ensembl_gene_id", "gene_id")


LIST_SUFFIXES = (".txt", ".csv", ".tsv", ".tab")


def configured_lists():
    """{name: path} of the reference lists given at start: `--reference <file or folder>` after the app's `--`,
    or the GWAS_REPORT_REFERENCE environment variable. A folder offers every list file in it."""
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--reference")
    args, _ = parser.parse_known_args(sys.argv[1:])
    given = args.reference or os.environ.get("GWAS_REPORT_REFERENCE")
    if not given:
        return {}
    path = Path(given).expanduser()
    if path.is_dir():
        files = sorted(f for f in path.iterdir() if f.is_file() and f.suffix.lower() in LIST_SUFFIXES)
    else:
        files = [path] if path.is_file() else []
    return {f.name: f for f in files}


def tokens(text):
    """Gene names from free text: separated by whitespace, commas or semicolons."""
    return [t.strip('"\'') for t in re.split(r"[\s,;]+", text) if t.strip('"\'')]


def read_table(data: bytes):
    """Gene names from an uploaded file: one per line, or a CSV / TSV with a gene column (else the first)."""
    text = data.decode("utf-8-sig", errors="replace")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    sep = next((s for s in ("\t", ",", ";") if s in lines[0]), None)
    if sep is None:
        names = tokens("\n".join(lines))
        return names[1:] if names and names[0].lower() in GENE_COLUMNS else names
    rows = [ln.split(sep) for ln in lines]
    header = [c.strip().strip('"').lower() for c in rows[0]]
    col = next((header.index(c) for c in GENE_COLUMNS if c in header), None)
    body = rows[1:] if col is not None else rows
    col = col or 0
    return [r[col].strip().strip('"') for r in body if len(r) > col and r[col].strip().strip('"')]


def match(names, genes: pd.DataFrame):
    """(set of gene ids, names not found): names are symbols or Ensembl ids (a version suffix is dropped)."""
    ids = set(genes["gene"])
    by_symbol = genes.groupby(genes["symbol"].str.upper())["gene"].agg(list).to_dict()
    found, missing = set(), []
    for name in dict.fromkeys(names):
        key = name.upper()
        if key.startswith("ENSG"):
            key = key.split(".")[0]
        if key in ids:
            found.add(key)
        elif key in by_symbol:
            found.update(by_symbol[key])
        else:
            missing.append(name)
    return found, missing


def _log_comb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, total, hits, draws):
    """P(X >= k) for X the reference genes among `draws` genes drawn from `total`, of which `hits` are in it."""
    lo, hi = max(k, draws - (total - hits), 0), min(hits, draws)
    if k <= 0:
        return 1.0
    if lo > hi:
        return 0.0
    logs = [_log_comb(hits, i) + _log_comb(total - hits, draws - i) - _log_comb(total, draws)
            for i in range(lo, hi + 1)]
    top = max(logs)
    return min(1.0, math.exp(top) * sum(math.exp(x - top) for x in logs))


def gained_lost(bundle, base_run, run, sig, reference):
    """Genes gained and lost by `run` against `base_run`, on the genes both scored; also how many genes both
    scored and how many of those are in the reference."""
    sig_base, sig_run = significant(bundle, base_run, sig), significant(bundle, run, sig)
    shared = sig_base.index.intersection(sig_run.index)
    sig_base, sig_run = sig_base.loc[shared], sig_run.loc[shared]
    gained = set(shared[(sig_run & ~sig_base).to_numpy()])
    lost = set(shared[(sig_base & ~sig_run).to_numpy()])
    return gained, lost, len(shared), len(reference & set(shared))


def summary(bundle, runs: pd.DataFrame, base_run, sig, reference):
    """One row per run: its significant genes in the reference, and what it gains and loses against the base."""
    rows = []
    for run in runs["run_id"]:
        mask = significant(bundle, run, sig)
        hits = set(mask.index[mask.to_numpy()])
        in_ref = len(hits & reference)
        row = {"run_id": run, "significant": len(hits), "sig_in_ref": in_ref,
               "sig_ref_share": in_ref / len(hits) if hits else float("nan")}
        if run != base_run:
            gained, lost, shared, ref_shared = gained_lost(bundle, base_run, run, sig, reference)
            g_ref = len(gained & reference)
            expected = len(gained) * ref_shared / shared if shared else float("nan")
            row.update(gained=len(gained), gained_in_ref=g_ref, gained_expected=expected,
                       enrichment=g_ref / expected if expected else float("nan"),
                       p=hypergeom_sf(g_ref, shared, ref_shared, len(gained)),
                       lost=len(lost), lost_in_ref=len(lost & reference))
        rows.append(row)
    return pd.DataFrame(rows)
