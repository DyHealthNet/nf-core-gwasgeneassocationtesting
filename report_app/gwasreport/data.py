"""Locate and load the report_data bundle written by bin/build_report_data.py"""

import argparse
import hashlib
import io
import json
import os
import re
import sys
import tempfile
import zipfile
from dataclasses import dataclass, field, replace
from functools import cached_property
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import streamlit as st

SCHEMA_VERSION = 1
REQUIRED = ["runs.parquet", "gene_scores.parquet", "genes.parquet",
            "mapping_stats.parquet", "mapping_genes.parquet", "mapping_overlap.parquet"]

CORE_DIMS = {
    "gwas": "GWAS",
    "method_label": "Method",
    "mapping_type": "Mapping type",
    "eqtl_tissue": "eQTL tissue",
    "hic_file": "Hi-C tissue",
}
PARAM_DIMS = {
    "pos_window": "Positional window",
    "eqtl_pval": "eQTL p threshold",
    "eqtl_tss": "eQTL TSS distance",
    "hic_dist": "Hi-C max distance",
    "hic_score": "Hi-C min score",
    "hic_up": "Hi-C promoter upstream",
    "hic_down": "Hi-C promoter downstream",
    "hic_res": "Hi-C resolution",
    "hic_anchor": "Hi-C anchor",
    "tom_expr": "TOM data",
    "tom_threshold": "TOM threshold",
    "tom_beta": "TOM beta",
    "score_genes": "Scored genes",
}
NA = "n/a"


def _fmt(v):
    if v is None or (isinstance(v, float) and np.isnan(v)) or v == "none":  # "none": a mapping with no tissue
        return NA
    if isinstance(v, (float, np.floating)):
        return f"{v:g}"
    return str(v)


@dataclass
class Bundle:
    root: Path
    meta: dict
    runs: pd.DataFrame
    scores: pd.DataFrame
    genes: pd.DataFrame
    mapping_stats: pd.DataFrame
    mapping_genes: pd.DataFrame
    mapping_overlap: pd.DataFrame
    # Data identity for cache keys (folder + file mtimes, + "::coding" when restricted)
    revision: str = ""
    _q_cache: dict = field(default_factory=dict, repr=False)
    _cov_cache: dict = field(default_factory=dict, repr=False)
    _snps_cache: dict = field(default_factory=dict, repr=False)

    @cached_property
    def run_index(self):
        return self.scores.groupby("run_id", observed=True).indices

    @cached_property
    def _gene_loci(self):
        return self.genes.set_index("gene")[["chr", "start", "end"]]

    @cached_property
    def symbol(self):
        return self.genes.set_index("gene")["symbol"]

    @cached_property
    def dims(self):
        """Dimension columns that exist, as display strings (n/a = not applicable)"""
        every = {**CORE_DIMS, **PARAM_DIMS}
        # the positional window comes right after the mapping type, before the extensions' own settings
        first = ["gwas", "method_label", "mapping_type", "pos_window"]
        order = first + [c for c in every if c not in first]
        return {c: every[c] for c in order if c in every and c in self.runs}

    @cached_property
    def varying_dims(self):
        return {c: lbl for c, lbl in self.dims.items() if self.runs[c].nunique() > 1}

    @property
    def has_snp_lists(self):
        return (self.root / "gene_snps.parquet").exists()

    def run_scores(self, run_id):
        """Gene scores of one run, indexed by gene id"""
        # runs without scored genes have no index entry
        return self.scores.iloc[self.run_index.get(run_id, [])].set_index("gene")

    def run_qvalues(self, run_id):
        if run_id not in self._q_cache:
            p = self.run_scores(run_id)["p"]
            self._q_cache[run_id] = bh_qvalues(p)
        return self._q_cache[run_id]

    def run_coverage(self, run_id):
        """Base pairs covered by the genes a run scored, overlapping genes counted once"""
        if run_id not in self._cov_cache:
            genes = self.run_scores(run_id).index
            loc = self._gene_loci.reindex(genes).dropna().sort_values(["chr", "start"])
            self._cov_cache[run_id] = union_length(loc)
        return self._cov_cache[run_id]

    def gene_snps(self, gene):
        """Every (mapping, SNP) of one gene; the last gene is cached"""
        last = self._snps_cache.get("last")
        if last is None or last[0] != gene:
            table = pq.read_table(self.root / "gene_snps.parquet", filters=[("gene", "=", gene)])
            last = (gene, table.to_pandas())
            self._snps_cache["last"] = last
        return last[1].copy()

    @property
    def has_exons(self):
        return (self.root / "exons.parquet").exists()

    @property
    def has_snp_pvalues(self):
        return (self.root / "snp_pvalues.parquet").exists()

    def gene_exons(self, gene):
        """Merged exons (start, end) of one gene; empty when the bundle has none"""
        if not self.has_exons:
            return pd.DataFrame({"start": [], "end": []})
        table = pq.read_table(self.root / "exons.parquet", filters=[("gene", "=", gene)])
        return table.to_pandas()[["start", "end"]].sort_values("start").reset_index(drop=True)

    def snp_pvalues(self, trait_id, snps):
        """p-value of each SNP in one trait's GWAS (snp, p); empty when the bundle has none"""
        empty = pd.DataFrame({"snp": [], "p": []})
        if not self.has_snp_pvalues:
            return empty
        path = self.root / "snp_pvalues.parquet"
        if "gwas_key" in pq.read_schema(path).names:
            keys = self.runs.loc[self.runs["trait_id"] == trait_id, "gwas_key"].dropna()
            if keys.empty:
                return empty
            flt = ("gwas_key", "=", keys.iloc[0])
        else:
            flt = ("trait_id", "=", trait_id)
        table = pq.read_table(path, filters=[flt, ("snp", "in", list(snps))])
        return table.to_pandas()[["snp", "p"]]

    def snp_coords(self, snps):
        """snp, chr, pos from snp_positions.parquet (SNPs whose id holds no position); empty without it"""
        path = self.root / "snp_positions.parquet"
        if not path.exists() or not len(snps):
            return pd.DataFrame({"snp": [], "chr": [], "pos": []})
        return pq.read_table(path, filters=[("snp", "in", list(snps))]).to_pandas()

    @property
    def has_snp_sources(self):
        """gene_snps.parquet says which mapping source (SOURCE_BITS) linked each SNP"""
        return self.has_snp_lists and "source" in pq.read_schema(self.root / "gene_snps.parquet").names

    @property
    def has_hic_regions(self):
        return (self.root / "hic_regions.parquet").exists()

    def hic_regions(self, hic_id, gene):
        """Hi-C regions (chr, start, end) a Hi-C mapping links to one gene; empty when there are none"""
        if not self.has_hic_regions or not isinstance(hic_id, str):
            return pd.DataFrame({"chr": [], "start": [], "end": []})
        table = pq.read_table(self.root / "hic_regions.parquet",
                              filters=[("hic_id", "=", hic_id), ("gene", "=", gene)])
        return table.to_pandas()[["chr", "start", "end"]].sort_values("start").reset_index(drop=True)

    @property
    def has_gene_types(self):
        return "gene_type" in self.genes and self.genes["gene_type"].ne("unknown").any()


CODING = "protein_coding"
_CHISQ1_MEDIAN = 0.4549364231195724
_NORMAL = NormalDist()


def _chisq_from_p(p):
    # Lower tail (z^2 is symmetric): 1 - p/2 rounds to 1 for p < ~1e-16
    return _NORMAL.inv_cdf(p / 2) ** 2


def lambda_gc(p: np.ndarray) -> float:
    """Median 1-df chi-square over its null median, as bin/build_report_data.py computes it.

    p -> chi-square is monotone, so the median chi-square is the chi-square of the
    median p (the mean of the two middle ones for an even count)
    """
    p = np.sort(p[np.isfinite(p) & (p > 0) & (p <= 1)])
    n = p.size
    if n == 0:
        return np.nan
    mid = n // 2
    med = _chisq_from_p(p[mid]) if n % 2 else (_chisq_from_p(p[mid - 1]) + _chisq_from_p(p[mid])) / 2
    return float(med / _CHISQ1_MEDIAN)


def run_stats(scores: pd.DataFrame) -> pd.DataFrame:
    """Per-run headline statistics, like the builder's (Bonferroni over the run's genes)"""
    rows = {}
    for run_id, p in scores.groupby("run_id", observed=True)["p"]:
        p = p.to_numpy(dtype=float)
        n = int(np.isfinite(p).sum())
        rows[run_id] = {
            "n_genes": n,
            "n_bonf": int((p < 0.05 / n).sum()) if n else 0,
            "n_nominal": int((p < 0.05).sum()),
            "min_p": float(np.nanmin(p)) if n else np.nan,
            "lambda_gc": lambda_gc(p),
        }
    return pd.DataFrame.from_dict(rows, orient="index")


def coding_only(bundle: Bundle) -> Bundle:
    """The bundle restricted to protein-coding genes (like the nMAGMA paper).

    Gene scores do not depend on which other genes were scored, so dropping the
    other genes afterwards equals scoring coding genes only; what changes is the
    Bonferroni denominator and every per-run statistic, which are recomputed
    """
    return _coding_only(str(bundle.root), _signature(bundle.root), bundle)


@st.cache_resource(show_spinner="Restricting to protein-coding genes…", max_entries=3)
def _coding_only(root_str: str, sig: str, _bundle: Bundle) -> Bundle:
    keep = set(_bundle.genes.loc[_bundle.genes["gene_type"] == CODING, "gene"])
    scores = _bundle.scores[_bundle.scores["gene"].isin(keep)].reset_index(drop=True)
    runs = _bundle.runs.copy()
    stats = run_stats(scores).reindex(runs["run_id"])
    for col in stats:
        runs[col] = stats[col].to_numpy()
    mapping_genes = _bundle.mapping_genes[_bundle.mapping_genes["gene"].isin(keep)].reset_index(drop=True)
    return replace(_bundle, runs=runs, scores=scores, mapping_genes=mapping_genes,
                   revision=f"{sig}::coding", _q_cache={}, _cov_cache={})


def union_length(loc: pd.DataFrame) -> int:
    """Total length of the union of intervals; loc has chr, start, end, sorted by chr, start"""
    if loc.empty:
        return 0
    end = loc["end"].to_numpy(dtype=np.int64)
    start = loc["start"].to_numpy(dtype=np.int64)
    chrom = loc["chr"].astype(str).to_numpy()
    reach = pd.Series(end).groupby(chrom).cummax().to_numpy()
    prev_reach = np.r_[-1, reach[:-1]]
    new_block = (np.r_[True, chrom[1:] != chrom[:-1]]) | (start > prev_reach)
    block = np.cumsum(new_block)
    spans = pd.DataFrame({"b": block, "s": start, "e": end}).groupby("b").agg(s=("s", "min"), e=("e", "max"))
    return int((spans["e"] - spans["s"]).sum())


def bh_qvalues(p: pd.Series) -> pd.Series:
    """Benjamini-Hochberg adjusted p-values, same index as p"""
    vals = p.to_numpy(dtype=float)
    ok = np.isfinite(vals)
    q = np.full(vals.shape, np.nan)
    pv = vals[ok]
    n = pv.size
    if n:
        order = np.argsort(pv)
        ranked = pv[order] * n / np.arange(1, n + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty(n)
        out[order] = np.minimum(ranked, 1.0)
        q[ok] = out
    return pd.Series(q, index=p.index)


def _drop_hic_flank(label):
    """'... HIC U0D0 Liver ...' -> '... HIC Liver ...': the Hi-C flank window stays out of the names"""
    return re.sub(r"\bHIC U\d+D\d+ ", "HIC ", str(label))


def _tidy_label(label):
    """nMAGMA's TOM networks are named 'nMAGMA_<tissue>_signifgenepairs'; the names show just the tissue"""
    return str(label).replace("nMAGMA ", "").replace(" signifgenepairs", "")


def flank_varies(runs):
    """True when the Hi-C mappings use more than one flank window (the 'U0D0' after HIC in the label)"""
    windows = runs["mapping_label"].astype(str).str.extract(r"\bHIC (U\d+D\d+) ")[0].dropna()
    return windows.nunique() > 1


def _prepare_runs(runs):
    runs = runs.copy()
    if not flank_varies(runs):
        runs["mapping_label"] = runs["mapping_label"].map(_drop_hic_flank)
    runs["mapping_label"] = runs["mapping_label"].map(_tidy_label)
    for col in {**CORE_DIMS, **PARAM_DIMS}:
        if col in runs:
            runs[col] = runs[col].map(_fmt)
    if "tom_expr" in runs:  # nMAGMA's co-expression networks are named after their tissue: show just that
        runs["tom_expr"] = runs["tom_expr"].str.replace(r"^nMAGMA_|_signifgenepairs$", "", regex=True)
    runs["run_label"] = runs["method_label"] + " · " + runs["gwas"] + " · " + runs["mapping_label"]
    return runs.sort_values(["gwas", "mapping_type", "eqtl_tissue", "hic_file", "method_label"]).reset_index(drop=True)


def _clean_stats(stats, runs):
    stats = stats.copy()
    if not flank_varies(runs):
        stats["mapping_label"] = stats["mapping_label"].map(_drop_hic_flank)
    stats["mapping_label"] = stats["mapping_label"].map(_tidy_label)
    return stats


def _signature(root: Path):
    # Data files and this file's mtime are in the key, so a rebuild or an edit reloads the bundle
    files = sorted([root / "meta.json", *root.glob("*.parquet")])
    stamps = ",".join(f"{f.name}={f.stat().st_mtime_ns}" for f in files if f.exists())
    return f"{root.resolve()}::{stamps}::{Path(__file__).stat().st_mtime_ns}"


@st.cache_resource(show_spinner="Loading report data…", max_entries=3)
def _load(root_str: str, sig: str) -> Bundle:
    root = Path(root_str)
    meta = json.loads((root / "meta.json").read_text())
    if meta.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(f"Unsupported bundle schema {meta.get('schema_version')} (expected {SCHEMA_VERSION}).")
    read = lambda name: pd.read_parquet(root / name)
    scores = read("gene_scores.parquet")
    scores["gene"] = scores["gene"].astype(str)
    mapping_genes = read("mapping_genes.parquet")
    mapping_genes["gene"] = mapping_genes["gene"].astype(str)
    mapping_genes["mapping_id"] = mapping_genes["mapping_id"].astype(str)
    return Bundle(
        root=root, meta=meta, runs=_prepare_runs(read("runs.parquet")), scores=scores,
        genes=read("genes.parquet"), mapping_stats=_clean_stats(read("mapping_stats.parquet"), read("runs.parquet")),
        mapping_genes=mapping_genes, mapping_overlap=read("mapping_overlap.parquet"), revision=sig,
    )


def is_bundle(path) -> bool:
    return path is not None and all((Path(path) / f).exists() for f in ["meta.json", *REQUIRED])


def _cli_data_dir():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--data")
    parser.add_argument("--data-zip")
    args, _ = parser.parse_known_args(sys.argv[1:])
    if args.data_zip:
        return extract_upload(Path(args.data_zip).read_bytes())
    if args.data and Path(args.data).suffix.lower() == ".zip":
        return extract_upload(Path(args.data).read_bytes())
    return args.data


def _secret_data_dir():
    try:
        return st.secrets.get("data_dir")
    except Exception:
        return None


def configured_data_dir():
    """First bundle found via --data/--data-zip, environment, secrets, or ./report_data"""
    for cand in (_cli_data_dir(), os.environ.get("GWAS_REPORT_DATA"), _secret_data_dir(), "report_data"):
        if cand and is_bundle(cand):
            return Path(cand)
    return None


def extract_upload(data: bytes) -> Path:
    """Unpack an uploaded bundle .zip once per content hash; returns the bundle folder"""
    digest = hashlib.sha1(data).hexdigest()[:16]
    target = Path(tempfile.gettempdir()) / f"gwas_report_{digest}"
    if not is_bundle(target) and not any(is_bundle(p) for p in target.glob("*")):
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            for member in zf.namelist():
                if Path(member).is_absolute() or ".." in Path(member).parts:
                    raise ValueError(f"Unsafe path in zip: {member}")
            zf.extractall(target)
    if is_bundle(target):
        return target
    for sub in target.glob("*"):
        if is_bundle(sub):
            return sub
    raise ValueError("The zip does not contain a report bundle (meta.json + *.parquet).")


def load_bundle(root: Path) -> Bundle:
    return _load(str(root), _signature(root))
