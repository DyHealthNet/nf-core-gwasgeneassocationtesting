"""Locus geometry for the gene locus plot: promoter, SNP positions and distant-block clustering."""

import numpy as np
import pandas as pd

PROMOTER_UP = 2000    # bp upstream of the TSS
PROMOTER_DOWN = 500   # bp downstream of the TSS
GENOME_WIDE_P = 5e-8


def tss(start, end, strand):
    return int(end) if strand == "-" else int(start)


def promoter(start, end, strand):
    """(left, right) of the fixed promoter region around the TSS, honouring the strand."""
    t = tss(start, end, strand)
    return (t - PROMOTER_DOWN, t + PROMOTER_UP) if strand == "-" else (t - PROMOTER_UP, t + PROMOTER_DOWN)


def snp_positions(snps: pd.Series, chrom) -> pd.DataFrame:
    """snp (CHR:POS:REF:ALT) -> snp, pos for the SNPs on `chrom`; unparsable ids are dropped."""
    parts = snps.astype(str).drop_duplicates().str.split(":", n=3, expand=True)
    if parts.shape[1] < 2:
        return pd.DataFrame({"snp": [], "pos": []})
    out = pd.DataFrame({"snp": snps.astype(str).drop_duplicates().to_numpy(),
                        "chr": parts[0].str.replace("^chr", "", regex=True).to_numpy(),
                        "pos": pd.to_numeric(parts[1], errors="coerce").to_numpy()})
    out = out.dropna(subset=["pos"])
    out = out[out["chr"] == str(chrom).replace("chr", "")]
    out["pos"] = out["pos"].astype("int64")
    return out[["snp", "pos"]].sort_values("pos").reset_index(drop=True)


def blocks(positions, anchor, gap, pad):
    """Panels of the locus plot: the gene's own zoom plus one panel per cluster of other SNPs.

    The anchor interval (gene with promoter, padded) is always its own panel, so the gene
    stays readable however many SNPs lie around it. SNPs outside it are clustered: sites
    closer than `gap` share a panel, each padded by at most `pad` and never into the
    anchor panel. Returns (list of (start, end) in position order, index of the anchor panel).
    """
    a0, a1 = int(anchor[0]) - pad, int(anchor[1]) + pad
    outside = sorted(int(p) for p in positions if p < a0 or p > a1)
    clusters = []
    for p in outside:
        if clusters and p - clusters[-1][1] <= gap:
            clusters[-1][1] = p
        else:
            clusters.append([p, p])
    room = min(pad, gap // 2)
    spans = []
    for s, e in clusters:
        lo, hi = max(s - room, 0), e + room
        if s > a1:
            lo = max(lo, a1 + 1)
        else:
            hi = min(hi, a0 - 1)
        spans.append((lo, hi))
    before = sum(1 for s, e in spans if e < a0)
    spans.insert(before, (a0, a1))
    return spans, before


def limit_blocks(spans, anchor_idx, best_p, keep):
    """At most `keep` blocks: the anchor block and those with the smallest best p-value.

    best_p: per-block minimum p (NaN when unknown). Returns (kept indices in position order, dropped count).
    """
    if len(spans) <= keep:
        return list(range(len(spans))), 0
    rest = sorted((i for i in range(len(spans)) if i != anchor_idx),
                  key=lambda i: (np.isnan(best_p[i]), best_p[i], i))
    kept = sorted([anchor_idx] + rest[:keep - 1])
    return kept, len(spans) - len(kept)


def lanes(intervals, pad=0):
    """Greedy lane per interval (sorted by start) so overlapping ones do not collide."""
    ends, out = [], []
    for s, e in intervals:
        for i, last in enumerate(ends):
            if s > last + pad:
                ends[i] = e
                out.append(i)
                break
        else:
            ends.append(e)
            out.append(len(ends) - 1)
    return out
