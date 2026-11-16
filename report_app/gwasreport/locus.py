"""Locus geometry for the track plot: promoter, SNP positions and distant-block clustering"""

import numpy as np
import pandas as pd

PROMOTER_UP = 2000    # bp upstream of the TSS
PROMOTER_DOWN = 500   # bp downstream of the TSS
GENOME_WIDE_P = 5e-8


def tss(start, end, strand):
    return int(end) if strand == "-" else int(start)


def promoter(start, end, strand):
    """(left, right) of the fixed promoter region around the TSS, honouring the strand"""
    t = tss(start, end, strand)
    return (t - PROMOTER_DOWN, t + PROMOTER_UP) if strand == "-" else (t - PROMOTER_UP, t + PROMOTER_DOWN)


def chrom_key(c):
    """Sort key of a chromosome name: 1..22, then X, Y, MT, then anything else"""
    c = str(c).replace("chr", "")
    return (0, int(c), "") if c.isdigit() else (1, {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(c, 99), c)


def snp_positions(snps: pd.Series, chrom=None, lookup=None) -> pd.DataFrame:
    """snp (CHR:POS:REF:ALT) -> snp, chr, pos, sorted by chromosome and position; only those on `chrom`
    when given. Ids without a position (rsIDs) are looked up with `lookup(ids)` (snp, chr, pos), else dropped"""
    uniq = snps.astype(str).drop_duplicates()
    parts = uniq.str.split(":", n=3, expand=True)
    if parts.shape[1] < 2:
        parts = pd.DataFrame({0: uniq.to_numpy(), 1: [None] * len(uniq)}, index=uniq.index)
    out = pd.DataFrame({"snp": uniq.to_numpy(),
                        "chr": parts[0].astype(str).str.replace("^chr", "", regex=True).to_numpy(),
                        "pos": pd.to_numeric(parts[1], errors="coerce").to_numpy()})
    if lookup is not None and out["pos"].isna().any():
        found = lookup(out.loc[out["pos"].isna(), "snp"])
        if len(found):
            found = found.assign(chr=found["chr"].astype(str), pos=pd.to_numeric(found["pos"]))
            out = pd.concat([out.dropna(subset=["pos"]), found[["snp", "chr", "pos"]]], ignore_index=True)
    out = out.dropna(subset=["pos"])
    if chrom is not None:
        out = out[out["chr"] == str(chrom).replace("chr", "")]
    out["pos"] = out["pos"].astype("int64")
    out = out.assign(_k=out["chr"].map(chrom_key)).sort_values(["_k", "pos"])
    return out[["snp", "chr", "pos"]].reset_index(drop=True)


def clusters(positions, gap, pad):
    """Panels for SNPs away from the gene (another chromosome): sites closer than `gap` share one, each
    padded by at most `pad`"""
    room = min(pad, gap // 2)
    out = []
    for p in sorted(int(p) for p in positions):
        if out and p - out[-1][1] <= gap:
            out[-1][1] = p
        else:
            out.append([p, p])
    return [(max(s - room, 0), e + room) for s, e in out]


def blocks(positions, anchor, gap, pad):
    """Panels of the track plot: the gene's own zoom plus one panel per cluster of other SNPs.

    The anchor interval (gene with promoter, padded) is always its own panel, so the gene
    stays readable however many SNPs lie around it. SNPs outside it are clustered: sites
    closer than `gap` share a panel, each padded by at most `pad` and never into the
    anchor panel. Returns (list of (start, end) in position order, index of the anchor panel)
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


def lanes(intervals, pad=0):
    """Greedy lane per interval (sorted by start) so overlapping ones do not collide"""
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


# Bits of gene_snps.parquet's `source` (SOURCE_BITS in bin/build_report_data.py), in lane order bottom-up
SOURCES = {1: "Positional", 4: "Hi-C", 2: "eQTL", 8: "TOM"}


def flank(start, end, strand, up, down):
    """(left, right) of the positional window: `up` bp upstream and `down` bp downstream of the gene"""
    up, down = int(up or 0), int(down or 0)
    return (start - down, end + up) if strand == "-" else (start - up, end + down)


def tss_ticks(lo, hi, tss_pos, n=4):
    """Round tick positions in [lo, hi], labelled as kb from the TSS; none in the outer tenth of each side"""
    span = max(hi - lo, 1)
    raw = span / n
    step = 10 ** np.floor(np.log10(raw))
    step *= next(m for m in (1, 2, 2.5, 5, 10) if raw <= m * step)
    first = tss_pos + np.ceil((lo - tss_pos) / step) * step
    edge = 0.1 * span
    vals = [v for v in np.arange(first, hi + 1, step) if lo + edge <= v <= hi - edge]
    if not vals:
        mid = (lo + hi) / 2
        step = 10 ** np.floor(np.log10(span / 10))
        vals = [tss_pos + round((mid - tss_pos) / step) * step]
    digits = 0 if step % 1000 == 0 else 1
    return vals, ["0" if abs(v - tss_pos) < step / 2 else f"{(v - tss_pos) / 1e3:+,.{digits}f}" for v in vals]
