"""Genes worth a look in Gene lookup: a few per GWAS and category, each with the run that shows why."""

import pandas as pd

from .labels import source_parts
from .stats import significant

# key: (name, meaning)
CATEGORIES = {
    "gained_eQTL": ("Gained by eQTL",
                    "Significant in a mapping with eQTL, not in the same mapping without eQTL."),
    "gained_Hi-C": ("Gained by Hi-C",
                    "Significant in a mapping with Hi-C, not in the same mapping without Hi-C."),
    "gained_TOM": ("Gained by TOM",
                   "Significant in a mapping with TOM, not in the same mapping without TOM."),
    "tissue": ("Tissue-specific",
               "Significant only in mappings that use one tissue, not when the same source uses another tissue."),
    "methods": ("Methods disagree",
                "In the same mapping significant with one scoring method and not with another."),
    "ref_gained": ("Reference gene gained",
                   "In the reference list; significant with an extension, not with the positional-only baseline."),
    "ref_lost": ("Reference gene lost",
                 "In the reference list; significant with the positional-only baseline, not with an extension."),
    "ref_missed": ("Reference gene missed",
                   "In the reference list and scored, but significant in no mapping."),
    "new": ("New candidate",
            "Not in the reference list, but significant in most mappings."),
}
SOURCE_COLS = {"eQTL": "eqtl_tissue", "Hi-C": "hic_file", "TOM": "tom_expr"}
COLUMNS = ["gwas", "category", "gene", "method_label", "mapping_id"]


def _long(bundle, sig):
    """One row per (run, gene) with the run's settings and whether the gene is significant in it."""
    runs = bundle.runs
    if not runs["method"].str.startswith("baseline").all():
        runs = runs[~runs["method"].str.startswith("baseline")]
    parts = []
    for run in runs["run_id"]:
        sc = bundle.run_scores(run)
        parts.append(pd.DataFrame({"run_id": run, "gene": sc.index, "p": sc["p"].to_numpy(),
                                   "z": sc["zstat"].to_numpy(),
                                   "sig": significant(bundle, run, sig).reindex(sc.index).fillna(False).to_numpy()}))
    cols = ["run_id", "gwas", "method_label", "mapping_id", "mapping_label", "mapping_type", "pos_window",
            *SOURCE_COLS.values()]
    long = pd.concat(parts, ignore_index=True).merge(runs[cols], on="run_id")
    long["mapping_id"] = long["mapping_id"].astype(str)
    long["ext"] = long["mapping_type"].str.lower() != "positional"
    return long


def _baseline(long):
    """Positional-only mapping per GWAS: U10D10 when there is one, else the first in the usual order."""
    out = {}
    for gwas, d in long[~long["ext"]].groupby("gwas"):
        labels = d.drop_duplicates("mapping_id").set_index("mapping_id")["mapping_label"]
        out[gwas] = next((m for m, lbl in labels.items() if lbl == "U10D10"),
                         min(labels.index, key=lambda m: (bool(source_parts(labels[m])), labels[m])))
    return out


def _pick(cands, n, used):
    """Up to n rows of `cands` (best first): genes not used yet, one per mapping before any second one."""
    out, maps = [], set()
    for spread in (True, False):
        for r in cands.itertuples(index=False):
            if len(out) == n:
                return out
            if r.gene in used or (spread and r.mapping_id in maps):
                continue
            out.append(r)
            used.add(r.gene)
            maps.add(r.mapping_id)
    return out


def _tokens(d):
    """mapping_id -> its extension settings {(source, tissue)} of the GWAS rows `d`."""
    return {m: frozenset((src, row[col]) for src, col in SOURCE_COLS.items() if row[col] != "n/a")
            for m, row in d.drop_duplicates("mapping_id").set_index("mapping_id").iterrows()}


def _gained_by(d, src):
    """Rows significant in a mapping with source `src` where the same mapping without it (same positional
    window and other extensions) is not, by Z gain (best first)."""
    tokens = _tokens(d)
    window = d.drop_duplicates("mapping_id").set_index("mapping_id")["pos_window"]
    key = {(window[m], t): m for m, t in tokens.items()}
    without = {m: key.get((window[m], frozenset(x for x in t if x[0] != src)))
               for m, t in tokens.items() if any(x[0] == src for x in t)}
    without = {m: w for m, w in without.items() if w is not None}
    if not without:
        return d.iloc[:0]
    w = d[["mapping_id", "method_label", "gene", "z", "sig"]].rename(
        columns={"mapping_id": "w", "z": "z0", "sig": "sig0"})
    e = d[d["sig"] & d["mapping_id"].isin(without)].assign(w=lambda x: x["mapping_id"].map(without))
    e = e.merge(w, on=["w", "method_label", "gene"], how="left")
    e = e[e["sig0"].ne(True)]
    return e.assign(score=e["z"] - e["z0"].fillna(0)).sort_values("score", ascending=False)


def _gained(d, base, reference=None):
    """Extension rows significant where the baseline is not, by Z gain (best first)."""
    b = d[d["mapping_id"] == base][["method_label", "gene", "z", "sig"]].rename(columns={"z": "z0", "sig": "sig0"})
    e = d[d["ext"] & d["sig"]].merge(b, on=["method_label", "gene"], how="left")
    e = e[e["sig0"].ne(True)]
    if reference is not None:
        e = e[e["gene"].isin(reference)]
    return e.assign(score=e["z"] - e["z0"].fillna(0)).sort_values("score", ascending=False)


def _lost(d, base, reference):
    """Extension rows not significant where the baseline is, for reference genes, by Z loss."""
    b = d[(d["mapping_id"] == base) & d["sig"] & d["gene"].isin(reference)][["method_label", "gene", "z"]]
    e = d[d["ext"] & ~d["sig"]].merge(b.rename(columns={"z": "z0"}), on=["method_label", "gene"])
    return e.assign(score=e["z0"] - e["z"]).sort_values("score", ascending=False)


def _tissue(d, base):
    """Genes whose significant mappings all share one tissue of a source that was also tried in other tissues;
    the row of the strongest significant run per gene."""
    tokens = _tokens(d)
    tried = {}  # source -> the tissues it is used with in this GWAS
    for toks in tokens.values():
        for src, val in toks:
            tried.setdefault(src, set()).add(val)
    base_sig = set(d.loc[(d["mapping_id"] == base) & d["sig"], "gene"])
    sig = d[d["sig"] & d["ext"] & ~d["gene"].isin(base_sig)]
    rows = []
    for gene, g in sig.groupby("gene"):
        shared = frozenset.intersection(*(tokens[m] for m in g["mapping_id"].unique()))
        if any(len(tried[src]) > 1 for src, _ in shared):
            rows.append(g.loc[g["z"].idxmax()])
    return pd.DataFrame(rows).sort_values("z", ascending=False) if rows else d.iloc[:0]


def _methods(d):
    """Rows significant with one method where another method on the same mapping is not, by Z difference."""
    left = d[d["sig"]]
    right = d[~d["sig"] & d["z"].notna()][["mapping_id", "gene", "method_label", "z"]]
    pairs = left.merge(right, on=["mapping_id", "gene"], suffixes=("", "_other"))
    pairs = pairs[pairs["method_label"] != pairs["method_label_other"]]
    return pairs.assign(score=pairs["z"] - pairs["z_other"]).sort_values("score", ascending=False)


def _missed(d, reference):
    """Reference genes scored but never significant: their strongest run, closest to significance first."""
    hit = set(d.loc[d["sig"], "gene"])
    r = d[d["gene"].isin(reference) & ~d["gene"].isin(hit) & d["z"].notna()]
    return r.loc[r.groupby("gene")["z"].idxmax()].sort_values("z", ascending=False) if len(r) else r


def _new(d, reference):
    """Genes outside the reference significant in at least half the runs: most often, then strongest, first."""
    r = d[~d["gene"].isin(reference)]
    share = r.groupby("gene")["sig"].mean()
    keep = share[share >= 0.5].index
    r = r[r["gene"].isin(keep) & r["sig"]]
    if r.empty:
        return r
    best = r.loc[r.groupby("gene")["z"].idxmax()]
    return best.assign(share=best["gene"].map(share)).sort_values(["share", "z"], ascending=False)


def suggestions(bundle, sig, reference=None, per=3) -> pd.DataFrame:
    """gwas, category (key of CATEGORIES), gene, method_label, mapping_id: up to `per` genes per GWAS and
    category, each gene at most once per GWAS. reference: set of gene ids, or None for no list."""
    long = _long(bundle, sig)
    base = _baseline(long)
    rows = []
    for gwas, d in long.groupby("gwas"):
        used, found = set(), {}
        b = base.get(gwas)
        if reference:
            if b:
                found["ref_gained"] = _pick(_gained(d, b, reference), per, used)
                found["ref_lost"] = _pick(_lost(d, b, reference), per, used)
            found["ref_missed"] = _pick(_missed(d, reference), per, used)
            found["new"] = _pick(_new(d, reference), per, used)
        for src in SOURCE_COLS:
            found[f"gained_{src}"] = _pick(_gained_by(d, src), per, used)
        if b:
            found["tissue"] = _pick(_tissue(d, b), per, used)
        if d["method_label"].nunique() > 1:
            found["methods"] = _pick(_methods(d), per, used)
        for cat in CATEGORIES:
            rows += [(gwas, cat, r.gene, r.method_label, r.mapping_id) for r in found.get(cat, [])]
    return pd.DataFrame(rows, columns=COLUMNS)
