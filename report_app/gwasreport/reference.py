"""Reference genes from the literature: read a gene list, compare runs against it.

The comparison is between two runs of the same GWAS and method: a baseline mapping and another one. Genes the
other run calls significant and the baseline does not are "gained", the reverse "lost". Gained genes that are
in the reference count for the other mapping, but only beyond chance: the expected number is the gained genes
times the reference's share of all genes both runs scored.
"""

import argparse
import csv
import io
import math
import os
import re
import sys
from pathlib import Path

import pandas as pd

from .stats import significant

# Header names that mark the gene column of a table, in order of preference.
GENE_COLUMNS = ("gene", "symbol", "gene_symbol", "gene_name", "hgnc_symbol", "ensembl", "ensembl_id", "name",
                "ensembl_gene_id", "gene_id")


LIST_SUFFIXES = (".txt", ".csv", ".scv", ".tsv", ".tab")


def _data_lines(data):
    """Keep a commented gene-column header while discarding ordinary comments."""
    text = data.decode("utf-8-sig", errors="replace")
    lines = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            candidate = line[1:].strip()
            first = re.split(r"[\t,;]", candidate, maxsplit=1)[0].strip().strip('"').lower()
            if lines or first not in GENE_COLUMNS:
                continue
            line = candidate
        lines.append(line)
    return lines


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
    lines = _data_lines(data)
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


def read_weights(data: bytes):
    """Read numeric values from an explicit weight column, keyed by the reference gene name."""
    lines = _data_lines(data)
    if not lines:
        return {}
    sep = next((s for s in ("\t", ",", ";") if s in lines[0]), None)
    if sep is None:
        return {}
    rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=sep))
    header = [c.strip().lower() for c in rows[0]]
    if "weight" not in header:
        return {}
    gene_col = next((header.index(c) for c in GENE_COLUMNS if c in header), 0)
    weight_col = header.index("weight")
    weights = {}
    for row in rows[1:]:
        if len(row) <= max(gene_col, weight_col):
            continue
        try:
            weight = float(row[weight_col])
        except ValueError:
            continue
        if row[gene_col].strip() and math.isfinite(weight):
            weights.setdefault(row[gene_col].strip(), weight)
    return weights


def match_weights(weights, genes: pd.DataFrame):
    """Match weights with the same symbol and Ensembl rules as the reference list."""
    ids = set(genes["gene"])
    by_symbol = genes.groupby(genes["symbol"].str.upper())["gene"].agg(list).to_dict()
    result = {}
    for name, weight in weights.items():
        key = name.upper().split(".")[0] if name.upper().startswith("ENSG") else name.upper()
        for gene in ([key] if key in ids else by_symbol.get(key, [])):
            result.setdefault(gene, weight)
    return result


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
    """Genes gained and lost by `run` against `base_run`, on the genes both scored; also the pool a gain can come
    from (genes both scored that the baseline does not call significant) and how many of those are in the
    reference."""
    sig_base, sig_run = significant(bundle, base_run, sig), significant(bundle, run, sig)
    shared = sig_base.index.intersection(sig_run.index)
    sig_base, sig_run = sig_base.loc[shared], sig_run.loc[shared]
    gained = set(shared[(sig_run & ~sig_base).to_numpy()])
    lost = set(shared[(sig_base & ~sig_run).to_numpy()])
    pool = set(shared[(~sig_base).to_numpy()])
    return gained, lost, len(pool), len(reference & pool)


def _test(found, drawn, total, hits):
    """Expected count, enrichment and one-sided p of `found` reference genes among `drawn` genes."""
    expected = drawn * hits / total if total else float("nan")
    return expected, found / expected if expected else float("nan"), hypergeom_sf(found, total, hits, drawn)


def summary(bundle, runs: pd.DataFrame, base_run, sig, reference):
    """One row per run, two views. sig_*: its significant genes among all genes it scored (no baseline).
    gained_*: the genes it calls significant and the baseline does not, tested among the genes both scored that
    the baseline does not call significant (`open`, `ref_open` of them in the reference); lost_*: the reverse."""
    rows = []
    for run in runs["run_id"]:
        mask = significant(bundle, run, sig)
        hits = set(mask.index[mask.to_numpy()])
        scored, ref_scored = len(mask), len(reference & set(mask.index))
        found = len(hits & reference)
        expected, enrichment, p = _test(found, len(hits), scored, ref_scored)
        row = {"run_id": run, "scored": scored, "ref_scored": ref_scored, "significant": len(hits),
               "sig_in_ref": found, "sig_expected": expected, "sig_enrichment": enrichment, "sig_p": p}
        if run != base_run:
            gained, lost, open_, ref_open = gained_lost(bundle, base_run, run, sig, reference)
            found = len(gained & reference)
            expected, enrichment, p = _test(found, len(gained), open_, ref_open)
            row.update(open=open_, ref_open=ref_open, gained=len(gained), gained_in_ref=found,
                       gained_expected=expected, gained_enrichment=enrichment, gained_p=p,
                       lost=len(lost), lost_in_ref=len(lost & reference))
        rows.append(row)
    return pd.DataFrame(rows)


def _quantile(q, total, hits, draws):
    """Smallest k with P(X <= k) >= q, X as in `hypergeom_sf`."""
    lo, hi = max(0, draws - (total - hits)), min(hits, draws)
    cdf = 0.0
    for i in range(lo, hi + 1):
        cdf += math.exp(_log_comb(hits, i) + _log_comb(total - hits, draws - i) - _log_comb(total, draws))
        if cdf >= q - 1e-12:
            return i
    return hi


def chance_band(total, hits, max_draws, points=80, level=0.90):
    """Where chance puts the number of reference genes among n genes drawn from `total` (`hits` of them in the
    reference), for n from 0 to `max_draws`: (n, lower, upper) of the central `level` range."""
    tail = (1 - level) / 2
    ns = sorted({round(max_draws * i / points) for i in range(points + 1)})
    return (ns, [_quantile(tail, total, hits, n) for n in ns], [_quantile(1 - tail, total, hits, n) for n in ns])


def coverage(bundle, run_ids, sig, reference):
    """One row per run, no mapping baseline: its significant genes, how many are reference genes, and the
    enrichment over chance among all genes it scored (the same numbers as the `sig_*` columns of `summary`,
    without the slower exact test, for the cross-GWAS / cross-method overview)."""
    rows = []
    for run in run_ids:
        mask = significant(bundle, run, sig)
        hits = set(mask.index[mask.to_numpy()])
        scored, ref_scored = len(mask), len(reference & set(mask.index))
        found = len(hits & reference)
        expected = len(hits) * ref_scored / scored if scored else float("nan")
        rows.append({"run_id": run, "scored": scored, "ref_scored": ref_scored, "significant": len(hits),
                     "in_ref": found, "expected": expected,
                     "enrichment": found / expected if expected else float("nan")})
    return pd.DataFrame(rows)
