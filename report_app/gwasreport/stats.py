"""Significance calls, gene sets and set comparisons"""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd

MODES = {
    "bonferroni": "Bonferroni",
    "fdr": "FDR (Benjamini-Hochberg)",
    "nominal": "Nominal p",
    "topn": "Top N genes",
}


@dataclass(frozen=True)
class Significance:
    mode: str = "bonferroni"
    alpha: float = 0.05
    top_n: int = 100

    def describe(self):
        if self.mode == "topn":
            return f"top {self.top_n} genes by p"
        if self.mode == "bonferroni":
            return f"Bonferroni p < {self.alpha:g} / n genes"
        if self.mode == "fdr":
            return f"BH q < {self.alpha:g}"
        return f"p < {self.alpha:g}"


def significant(bundle, run_id, sig: Significance) -> pd.Series:
    """Boolean per gene of one run (index = gene id)"""
    p = bundle.run_scores(run_id)["p"]
    if sig.mode == "bonferroni":
        n = int(p.notna().sum())
        return p < (sig.alpha / n if n else 0)
    if sig.mode == "fdr":
        return bundle.run_qvalues(run_id) < sig.alpha
    if sig.mode == "nominal":
        return p < sig.alpha
    ranks = p.rank(method="first")
    return ranks <= sig.top_n


def n_significant(bundle, run_ids, sig: Significance) -> pd.Series:
    return pd.Series({r: int(significant(bundle, r, sig).sum()) for r in run_ids})


def common_genes(bundle, run_ids):
    genes = None
    for r in run_ids:
        g = set(bundle.run_scores(r).index)
        genes = g if genes is None else genes & g
    return genes or set()


def gene_sets(bundle, runs: pd.DataFrame, sig: Significance, common_only: bool):
    """{set label: set of significant genes} for the rows of ``runs`` (needs a 'set_label' column)"""
    universe = common_genes(bundle, runs["run_id"]) if common_only else None
    sets = {}
    for _, row in runs.iterrows():
        mask = significant(bundle, row["run_id"], sig)
        genes = set(mask.index[mask.to_numpy()])
        sets[row["set_label"]] = genes & universe if universe is not None else genes
    return sets


def membership(sets: dict) -> pd.DataFrame:
    genes = sorted(set().union(*sets.values())) if sets else []
    return pd.DataFrame({name: [g in s for g in genes] for name, s in sets.items()},
                        index=pd.Index(genes, name="gene"))


def intersections(sets: dict, min_size=1, max_bars=40, sort_by="size"):
    """Exclusive intersections (UpSet semantics): each gene counted once, in its exact membership pattern"""
    names = list(sets)
    mem = membership(sets)
    if mem.empty:
        return pd.DataFrame(columns=["pattern", "degree", "size", "genes"]), names
    keys = mem.apply(lambda r: tuple(r.to_numpy()), axis=1)
    groups = mem.groupby(keys).groups
    rows = [{"pattern": pat, "degree": int(sum(pat)), "size": len(idx), "genes": list(idx)}
            for pat, idx in groups.items() if any(pat)]
    df = pd.DataFrame(rows)
    df = df[df["size"] >= min_size]
    if sort_by == "degree":
        df = df.sort_values(["degree", "size"], ascending=[True, False])
    else:
        df = df.sort_values(["size", "degree"], ascending=[False, True])
    return df.head(max_bars).reset_index(drop=True), names


def jaccard_matrix(sets: dict) -> pd.DataFrame:
    """Pairwise Jaccard index of the sets, via one membership matrix (fast for hundreds of sets)"""
    names = list(sets)
    genes = {g: i for i, g in enumerate(set().union(*sets.values()))} if sets else {}
    member = np.zeros((len(names), len(genes)), dtype=np.float32)
    for i, n in enumerate(names):
        member[i, [genes[g] for g in sets[n]]] = 1
    inter = member @ member.T
    size = member.sum(axis=1)
    union = size[:, None] + size[None, :] - inter
    jac = np.divide(inter, union, out=np.full(union.shape, np.nan, dtype=np.float64), where=union > 0)
    np.fill_diagonal(jac, 1.0)
    return pd.DataFrame(jac, index=names, columns=names)


def zstat_table(bundle, runs: pd.DataFrame, common_only: bool) -> pd.DataFrame:
    """Wide gene x set table of Z statistics"""
    cols = {row["set_label"]: bundle.run_scores(row["run_id"])["zstat"] for _, row in runs.iterrows()}
    wide = pd.DataFrame(cols)
    return wide.dropna() if common_only else wide


EXACT_SPEARMAN_MAX = 40


def spearman(wide: pd.DataFrame) -> pd.DataFrame:
    """Pairwise Spearman over each pair's shared genes. Up to EXACT_SPEARMAN_MAX sets ranked within the
    shared genes; beyond, Pearson of each set's own ranks (pairwise re-ranking takes minutes there)"""
    if not wide.isna().to_numpy().any():
        return wide.rank().corr(min_periods=10)
    if wide.shape[1] <= EXACT_SPEARMAN_MAX:
        return wide.corr(method="spearman", min_periods=10)
    ranks = wide.rank().to_numpy(dtype=np.float64)
    mask = ~np.isnan(ranks)
    m = mask.astype(np.float64)
    r = np.where(mask, ranks, 0.0)
    n = m.T @ m
    sx = r.T @ m
    sxx = (r * r).T @ m
    cov = n * (r.T @ r) - sx * sx.T
    var = (n * sxx - sx * sx) * (n * sxx - sx * sx).T
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = cov / np.sqrt(var)
    rho[(n < 10) | ~np.isfinite(rho)] = np.nan
    return pd.DataFrame(np.clip(rho, -1, 1), index=wide.columns, columns=wide.columns)


def topk_overlap(p_ref: pd.Series, p_other: pd.Series, ks):
    """Share of the reference's top-k genes that are also in the other run's top-k"""
    shared = p_ref.index.intersection(p_other.index)
    ref = p_ref.loc[shared].sort_values().index
    oth = p_other.loc[shared].sort_values().index
    return [len(set(ref[:k]) & set(oth[:k])) / k if k <= len(shared) else np.nan for k in ks]
