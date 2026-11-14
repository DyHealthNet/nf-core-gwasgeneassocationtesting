#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) The nf-core/gwasgeneassociationtesting team
"""fastBAT, mBAT and mBAT-combo on the pipeline's .annot SNP sets.

GCTA --mBAT-combo only takes gene windows, so it cannot use distal eQTL / Hi-C / TOM
SNPs. This script scores arbitrary SNP sets from one LD matrix per set:
  P_fastBAT    sum of the SNP chi2 (b/se)^2 after LD pruning at r^2 > --fastbat-r2,
               null = sum_j lambda_j chi2_1 over the eigenvalues of the pruned LD
               (Bakshi et al., Sci Rep 2016); p value by exact numerical inversion
  P_mBAT       truncated-eigen quadratic form of the z scores (Li et al., AJHG 2023);
               eigenvalues tied at the cut are kept together (--eigen-tie-tol)
  P_mBATcombo  ACAT (equal weights) of P_fastBAT and P_mBAT
Written from the papers and black-box tests of the GCTA binaries, no GCTA code.
Details and validation: docs/pascalx_mbat_combo_internals.md, docs/validation.md.
"""
import os

# One BLAS thread per worker; the workers are the parallelism. Must precede numpy.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import multiprocessing as mp
import sys
import time

import numpy as np
import pandas as pd
import scipy.linalg
from scipy.stats import chi2

COLUMNS = ["Gene", "Chr", "Start", "End", "No.SNPs", "SNP_start", "SNP_end", "TopSNP",
           "TopSNP_Pvalue", "No.Eigenvalues", "Chisq_mBAT", "P_mBATcombo", "P_mBAT",
           "Chisq_fastBAT", "P_fastBAT"]
EIG_TOL = 1e-10
# Eigenvalues closer than this (relative to the largest) count as tied at the mBAT cut
TIE_TOL = 1e-9
MAX_FREQ_DIFF = 0.2
READ_ROWS = 2_000_000


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------- mBAT

def n_eigen(lam, prop):
    """Number of leading eigenvalues (descending) that explain more than prop of the
    positive sum, extended over eigenvalues tied with the last one kept: a cut inside a
    group of equal eigenvalues would make the statistic depend on the eigensolver"""
    if prop >= 1:
        return len(lam)
    c = np.cumsum(lam)
    k = min(int(np.searchsorted(c, prop * c[-1], side="right")) + 1, len(lam))
    tol = TIE_TOL * lam[0]
    while k < len(lam) and lam[k - 1] - lam[k] <= tol:
        k += 1
    return k


def mbat_stat(lam, vec, z, prop):
    """Quadratic form z' U_k diag(1/lambda_k) U_k' z over the top-k eigenpairs.
    lam / vec: eigenpairs of the LD matrix, any order. Returns (k, chisq, p)."""
    keep = lam > EIG_TOL
    lam, vec = lam[keep], vec[:, keep]
    order = np.argsort(-lam, kind="stable")
    lam, vec = lam[order], vec[:, order]
    if len(lam) == 0:
        raise ValueError("no positive eigenvalue")
    k = n_eigen(lam, prop)
    proj = vec[:, :k].T @ z
    stat = float(np.sum(proj * proj / lam[:k]))
    return k, stat, float(chi2.sf(stat, k))


# --------------------------------------------------------------------------- fastBAT

def fastbat_prune(x, setpos, r2_cut, block=256):
    """LD pruning of fastBAT. x: standardised genotypes (rows = SNPs, unit norm), setpos:
    position of each row in the set as listed. A pair with r^2 > r2_cut drops one SNP:
    SNPs are ranked by their number of such partners in the set (fewest first, ties in
    set order) and of each pair the later-ranked SNP is dropped. This reproduces GCTA
    fastBAT on single sets (black-box tests, docs/validation.md). Returns a keep mask."""
    n = len(x)
    if n == 1:
        return np.ones(1, dtype=bool)
    deg = np.zeros(n, dtype=np.int64)
    pi, pj = [], []
    for lo in range(0, n, block):
        hi = min(n, lo + block)
        r = x[lo:hi] @ x[lo:].T                              # rows lo..hi, columns lo..n
        hit = r * r > r2_cut
        hit[:, :hi - lo] &= np.triu(np.ones((hi - lo, hi - lo), dtype=bool), 1)
        ii, jj = np.nonzero(hit)
        if len(ii):
            ii, jj = (ii + lo).astype(np.int32), (jj + lo).astype(np.int32)
            pi.append(ii)
            pj.append(jj)
            deg += np.bincount(ii, minlength=n) + np.bincount(jj, minlength=n)
    keep = np.ones(n, dtype=bool)
    if pi:
        rank = np.empty(n, dtype=np.int64)
        rank[np.lexsort((setpos, deg))] = np.arange(n)
        pi, pj = np.concatenate(pi), np.concatenate(pj)
        keep[np.where(rank[pi] > rank[pj], pi, pj)] = False
    return keep


def _saddle_d(lam, x):
    """d = 1 - 2s at the saddle point s of K(s) = -1/2 sum log(1 - 2 lam s), lam scaled to
    max 1: root of sum lam / ((1 - lam) + lam d) = x. Newton in log d, bisection guarded;
    the root lies in [1/x, n/x]."""
    t_lo, t_hi = np.log(1.0 / x), np.log(len(lam) / x)
    t = 0.5 * (t_lo + t_hi)
    for _ in range(200):
        d = np.exp(t)
        den = (1.0 - lam) + lam * d
        f = np.sum(lam / den)
        g = np.log(f / x)
        if g > 0:
            t_lo = t
        else:
            t_hi = t
        slope = -np.sum(lam * lam * d / (den * den)) / f        # d log f / d t
        tn = t - g / slope
        if not t_lo < tn < t_hi:
            tn = 0.5 * (t_lo + t_hi)
        if abs(tn - t) <= 1e-15 * max(1.0, abs(t)):
            return np.exp(tn)
        t = tn
    return np.exp(t)


def wchisq_sf(lam, x, h=0.15, gamma=0.5, tol=1e-18, max_u=400.0):
    """P(sum_j lam_j chi2_1 > x), lam > 0.

    Exact numerical inversion of the moment generating function (Bromwich integral)
    on the parabola s = c + alpha tau^2 + i tau through the saddle point c of the
    cumulant generating function, which opens to the right around the branch cuts;
    the trapezoid rule converges geometrically there, and the factor exp(K(c) - c x)
    is taken out, so the relative error stays <= 3e-13 down to p ~ 1e-300 (validated
    against 50-digit mpmath references, docs/validation.md)."""
    lam = np.asarray(lam, dtype=float)
    lam = lam[lam > 0]
    if not x > 0 or len(lam) == 0:
        return 1.0
    lmax = lam.max()
    lam, x = lam / lmax, x / lmax
    if len(lam) == 1:
        return float(chi2.sf(x, 1))
    mu = lam.sum()
    d = _saddle_d(lam, x)
    a = (1.0 - lam) + lam * d                                  # 1 - 2 lam c, no cancellation
    c = 0.5 * (1.0 - d)
    sig = 1.0 / np.sqrt(np.sum(2.0 * lam * lam / (a * a)))     # 1 / sqrt(K''(c))
    if abs(c) < sig:
        # Pole of 1/s at 0 too close to the saddle point: cross the real axis further out
        c = min(sig, 0.25) if x > mu else -sig
        a = 1.0 - 2.0 * lam * c
        sig = 1.0 / np.sqrt(np.sum(2.0 * lam * lam / (a * a)))
    # Curvature: the parabola adds at most exp(-gamma u^2) to the decay in u = tau / sig
    alpha = gamma / (sig * max(1.0, x * sig))
    log_base = -0.5 * np.sum(np.log(a)) - c * x
    ratio = lam / a
    total, f0, lo = 0.0, None, 0
    while lo * h < max_u:
        u = h * np.arange(lo, lo + 64)
        tau = sig * u
        ds = alpha * tau * tau + 1j * tau                      # s - c
        lk = -0.5 * np.sum(np.log1p(-2.0 * ds[None, :] * ratio[:, None]), axis=0) - ds * x
        f = np.imag(np.exp(lk) * (2.0 * alpha * tau + 1j) / (c + ds))
        if lo == 0:
            f0 = abs(f[0])
            f[0] *= 0.5
        total += f.sum()
        lo += 64
        if np.max(np.abs(f[-8:])) < tol * f0:
            break
    val = total * h * sig / np.pi
    if c < 0:
        return float(min(1.0, max(0.0, 1.0 + np.exp(log_base) * val)))
    return float(min(1.0, np.exp(log_base) * val))


def fastbat_stat(x, chisq, setpos, r2_cut, lam_all=None):
    """fastBAT on one set. lam_all: eigenvalues of the unpruned LD, reused when nothing
    is pruned. Returns (chisq_obs, p)."""
    keep = fastbat_prune(x, setpos, r2_cut)
    stat = float(np.sum(chisq[keep]))
    if keep.all() and lam_all is not None:
        lam = lam_all
    else:
        xk = x[keep]
        gram = xk @ xk.T if len(xk) <= xk.shape[1] else xk.T @ xk
        lam = scipy.linalg.eigvalsh(gram, driver="evr")
    lam = lam[lam > EIG_TOL]
    return stat, wchisq_sf(lam, stat)


# --------------------------------------------------------------------------- ACAT

def _cot_pi(p, scale=1.0):
    """scale * tan((0.5 - p) * pi) = scale * cot(pi * p), without the cancellation of
    0.5 - p. For p < 1e-15 cot(pi p) = 1 / (pi p) to double precision; scale keeps that
    finite for p down to the smallest subnormal."""
    p = np.asarray(p, dtype=float)
    out = np.empty_like(p)
    tiny, lo = p < 1e-15, (p >= 1e-15) & (p < 0.5)
    hi = p >= 0.5
    out[tiny] = (scale / p[tiny]) / np.pi
    out[lo] = scale / np.tan(np.pi * p[lo])
    out[hi] = -scale / np.tan(np.pi * (1.0 - p[hi]))
    return out


def acat(pvals, weights=None):
    """ACAT: Cauchy combination, P = upper tail of Cauchy at T = sum w_i tan((0.5 - p_i) pi).
    Computed without the 1 - pcauchy() cancellation, so P stays exact below 1e-15.
    NaN p are ignored; p == 0 gives 0; p == 1 is taken as 1 - 1e-16 (as GCTA)."""
    p = np.asarray(pvals, dtype=float)
    w = np.full(len(p), 1.0) if weights is None else np.asarray(weights, dtype=float)
    ok = ~np.isnan(p)
    p, w = p[ok], w[ok]
    if len(p) == 0:
        return float("nan")
    if np.any((p < 0) | (p > 1)):
        raise ValueError("p values must lie in [0, 1]")
    if np.any(p == 0):
        return 0.0
    w = w / w.sum()
    p = np.where(p == 1, 1 - 1e-16, p)
    pmin = p.min()
    if pmin < 1e-300:
        # 1 / tan(pi p) would overflow: scale T by pmin, upper tail is then 1 / (pi T)
        s = float(np.sum(w * _cot_pi(p, scale=pmin)))
        return float(pmin / (np.pi * s))
    t = float(np.sum(w * _cot_pi(p)))
    if t > 0:
        # upper Cauchy tail 0.5 - atan(t)/pi == atan(1/t)/pi, which keeps its precision
        return float(np.arctan(1.0 / t) / np.pi)
    return float(0.5 + np.arctan(-t) / np.pi)


# --------------------------------------------------------------------------- alignment

def align_alleles(g_a1, g_a2, g_freq, p_a1, p_a2, p_freq, max_diff=MAX_FREQ_DIFF):
    """Align GWAS alleles to the panel (.bim A1 = column 5). Returns (sign, keep, filled):
    sign +1 if GWAS A1/A2 equal bim A1/A2, -1 if swapped (beta flips, freq -> 1 - freq);
    keep is False for allele mismatches and for |aligned freq - panel A1 freq| > max_diff.
    A missing GWAS frequency is taken from the panel (filled), so it never fails the check."""
    g_a1, g_a2, p_a1, p_a2 = (np.asarray(x, dtype=object) for x in (g_a1, g_a2, p_a1, p_a2))
    same = (g_a1 == p_a1) & (g_a2 == p_a2)
    swap = (g_a1 == p_a2) & (g_a2 == p_a1) & ~same
    sign = np.where(same, 1.0, np.where(swap, -1.0, 0.0))
    g_freq = np.asarray(g_freq, dtype=float)
    p_freq = np.asarray(p_freq, dtype=float)
    filled = np.isnan(g_freq) & (same | swap) & ~np.isnan(p_freq)
    freq = np.where(swap, 1.0 - g_freq, g_freq)
    freq = np.where(filled, p_freq, freq)
    with np.errstate(invalid="ignore"):
        close = np.abs(freq - p_freq) <= max_diff
    return sign, (same | swap) & close, filled


def standardise(geno):
    """Rows = SNPs. Centred and scaled to unit norm, so X X' is the correlation matrix."""
    x = geno - geno.mean(axis=1, keepdims=True)
    return x / np.sqrt(np.einsum("ij,ij->i", x, x))[:, None]


def ld_eigen(x):
    """Eigenpairs of R = X X' (x from standardise(), SNPs x samples).
    n <= N: dense eigh of R. n > N: R has rank <= N, so the thin SVD of X gives its
    non-zero eigenpairs without the n x n matrix; dgesdd sometimes does not converge,
    then dgesvd, then the N x N Gram matrix."""
    n, n_samples = x.shape
    if n <= n_samples:
        return scipy.linalg.eigh(x @ x.T, driver="evr")
    for drv in ("gesdd", "gesvd"):
        try:
            u, s, _ = scipy.linalg.svd(x, full_matrices=False, lapack_driver=drv,
                                       check_finite=False)
            return s * s, u
        except np.linalg.LinAlgError:
            log(f"SVD ({drv}) did not converge for a set of {n} SNPs"
                + ("; trying gesvd" if drv == "gesdd" else "; using the Gram-matrix eigen path"))
    lam, w = scipy.linalg.eigh(x.T @ x, driver="evr")
    keep = lam > EIG_TOL
    lam, w = lam[keep], w[:, keep]
    return lam, (x @ w) / np.sqrt(lam)


# --------------------------------------------------------------------------- PLINK .bed

# 2-bit genotype codes, lowest bits = first sample: 00 hom A1, 01 missing, 10 het, 11 hom A2
_A1_COUNT = np.array([2.0, np.nan, 1.0, 0.0])
_DECODE = _A1_COUNT[(np.arange(256)[:, None] >> (2 * np.arange(4))) & 3]          # 256 x 4


class Bed:
    """SNP-major PLINK .bed, read with pread (no mmap: forked workers would each count
    the touched file pages in their RSS)."""

    def __init__(self, path, n_samples, n_snps):
        self.fd = os.open(path, os.O_RDONLY)
        self.n = n_samples
        self.nb = (n_samples + 3) // 4
        magic = os.pread(self.fd, 3, 0)
        if magic != b"\x6c\x1b\x01":
            raise SystemExit(f"{path}: not a SNP-major PLINK .bed")
        size = os.fstat(self.fd).st_size
        if size != 3 + self.nb * n_snps:
            raise SystemExit(f"{path}: size {size} does not fit {n_snps} SNPs x {n_samples} samples")

    def raw(self, idx):
        """Packed bytes of the SNPs idx (sorted), reading runs of nearby SNPs at once."""
        out = np.empty((len(idx), self.nb), dtype=np.uint8)
        if not len(idx):
            return out
        breaks = np.flatnonzero(np.diff(idx) > 64) + 1
        for run in np.split(np.arange(len(idx)), breaks):
            lo, hi = idx[run[0]], idx[run[-1]] + 1
            buf = os.pread(self.fd, (hi - lo) * self.nb, 3 + lo * self.nb)
            block = np.frombuffer(buf, dtype=np.uint8).reshape(hi - lo, self.nb)
            out[run] = block[idx[run] - lo]
        return out

    def genotypes(self, idx):
        """A1 allele counts, SNPs x samples (float64, NaN = missing)."""
        return _DECODE[self.raw(idx)].reshape(len(idx), -1)[:, :self.n]

    def snp_stats(self, idx, chunk=200_000):
        """Per SNP of idx (sorted panel rows): A1 frequency, any missing, polymorphic
        (>= 2 distinct genotypes). Counts the 2-bit codes with popcounts."""
        valid = np.full(self.nb, 0xFF, dtype=np.uint8)
        r = self.n - 4 * (self.nb - 1)                     # samples in the last byte
        valid[-1] = (1 << (2 * r)) - 1                     # padding bits are not samples
        m = len(idx)
        freq = np.empty(m)
        missing = np.empty(m, dtype=bool)
        poly = np.empty(m, dtype=bool)
        count = lambda v: np.bitwise_count(v).sum(axis=1, dtype=np.int64)
        for lo in range(0, m, chunk):
            hi = min(m, lo + chunk)
            b = self.raw(idx[lo:hi]) & valid
            low, high = b & 0x55, (b >> 1) & 0x55
            hom2, miss, het = count(low & high), count(low & ~high), count(high & ~low)
            hom1 = self.n - hom2 - miss - het
            with np.errstate(invalid="ignore", divide="ignore"):
                freq[lo:hi] = (2 * hom1 + het) / (2.0 * (self.n - miss))
            missing[lo:hi] = miss > 0
            poly[lo:hi] = ((hom1 > 0).astype(int) + (het > 0) + (hom2 > 0)) >= 2
        return freq, missing, poly


# --------------------------------------------------------------------------- worker state
# Set in the parent before the fork; the workers only read numpy arrays (no Python
# objects), so copy-on-write leaves them shared.
S = {}


def score_gene(gi):
    """Score set gi. Returns a tuple of numbers, or None (logged) on failure."""
    loc = S["indices"][S["indptr"][gi]:S["indptr"][gi + 1]]    # local rows, set order
    try:
        srt = np.argsort(loc, kind="stable")
        loc = loc[srt]                                          # panel order
        x = standardise(S["bed"].genotypes(S["rows"][loc]))
        lam, vec = ld_eigen(x)
        z = S["z"][loc]
        k, stat, p_mbat = mbat_stat(lam, vec, z, S["prop"])
        fb_stat, p_fb = fastbat_stat(x, z * z, srt, S["r2"], lam_all=lam)
        p = S["p"][loc]
        top = int(np.flatnonzero(p == p.min())[0])              # ties: first in panel order
        n_ties = int(np.sum(p == p[top]))
        rank = S["rank"][loc]
        return (gi, len(loc), int(loc[np.argmin(rank)]), int(loc[np.argmax(rank)]),
                int(loc[top]), n_ties, k, stat, p_mbat, fb_stat, p_fb)
    except Exception as e:  # one bad gene must not stop the others
        log(f"Gene {S['genes'][gi]}: {type(e).__name__}: {e}")
        return None


# --------------------------------------------------------------------------- inputs

def parse_annot(path):
    """gene <tab> chr:start:end <tab> snp1 <tab> snp2 ...; a gene listed twice keeps its
    last line (and the position of that line)."""
    sets = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            snps = [s for s in f[2:] if s]
            if len(f) < 3 or not snps:
                continue
            sets.pop(f[0], None)
            sets[f[0]] = snps
    return sets


def sep_of(path):
    """Tab if the first line has one (fast C parser), else any whitespace."""
    with open(path) as fh:
        return "\t" if "\t" in fh.readline() else r"\s+"


def read_inputs(bfile, ma_path):
    """Panel SNPs that are in the GWAS, with their GWAS row. .ma columns by position
    (SNP A1 A2 freq b se p N, as GCTA reads them); the first of a duplicated id wins in
    both files. Returns (bim table with column 'row' = panel row, GWAS table in the same
    order, number of panel variants)."""
    bim = pd.read_csv(f"{bfile}.bim", sep=sep_of(f"{bfile}.bim"), header=None,
                      usecols=[0, 1, 3, 4, 5], names=["chr", "snp", "pos", "A1", "A2"],
                      dtype={"chr": str, "snp": str, "A1": str, "A2": str},
                      keep_default_na=False, engine="c")
    n_variants = len(bim)
    bim["row"] = np.arange(n_variants)
    bim = bim[~bim.snp.duplicated(keep="first")]
    sep = sep_of(ma_path)
    head = pd.read_csv(ma_path, sep=sep, nrows=0).columns
    ma = pd.read_csv(ma_path, sep=sep, usecols=list(head[:7]),
                     dtype={c: str for c in head[:3]})[list(head[:7])]
    ma.columns = ["snp", "A1", "A2", "freq", "beta", "se", "p"]
    ma = ma.drop_duplicates("snp", keep="first")
    row = pd.Index(ma.snp).get_indexer(bim.snp)
    bim = bim[row >= 0].reset_index(drop=True)
    ma = ma.iloc[row[row >= 0]].reset_index(drop=True).drop(columns="snp")
    for c in ("freq", "beta", "se", "p"):
        ma[c] = pd.to_numeric(ma[c], errors="coerce")
    return bim, ma, n_variants


def fmt(v):
    """Like R data.table::fwrite: 15 significant digits."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NA"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{v:.15g}"


def main():
    global TIE_TOL
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ma", required=True, help="GWAS in GCTA .ma format (SNP A1 A2 freq b se p N); freq may be NA.")
    ap.add_argument("--annot", required=True, help="Pipeline .annot SNP sets.")
    ap.add_argument("--bfile", required=True, help="Reference PLINK prefix (.bed/.bim/.fam), full panel or a subset.")
    ap.add_argument("--annotation", required=True,
                    help="Gene annotation TSV (gene chr start end strand symbol).")
    ap.add_argument("--prop", type=float, default=0.9,
                    help="Share of the LD eigenvalue sum the mBAT eigenvectors explain [0.9].")
    ap.add_argument("--fastbat-r2", type=float, default=0.9,
                    help="fastBAT LD pruning: of a pair with r^2 above this one SNP is dropped [0.9, as GCTA].")
    ap.add_argument("--eigen-tie-tol", type=float, default=TIE_TOL,
                    help="mBAT cut: eigenvalues within this share of the largest count as tied "
                         "with the last one kept and are kept too; 0 = plain cut [1e-9].")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=1, help="Genes scored in parallel by forked workers [1].")
    ap.add_argument("--bed-allele", choices=["A1", "A2"], default="A1",
                    help="Which .bim allele the .bed genotypes count; PLINK 1 .bed counts A1 (column 5) [A1].")
    args = ap.parse_args()
    if not 0 < args.prop <= 1:
        raise SystemExit("--prop must be in (0, 1]")
    if not 0 < args.fastbat_r2 <= 1:
        raise SystemExit("--fastbat-r2 must be in (0, 1]")
    if args.eigen_tie_tol < 0:
        raise SystemExit("--eigen-tie-tol must be >= 0")
    TIE_TOL = args.eigen_tie_tol                                # read by n_eigen in the workers
    t0 = time.time()

    bim, g, n_variants = read_inputs(args.bfile, args.ma)
    n_samples = sum(1 for _ in open(f"{args.bfile}.fam"))
    bed = Bed(f"{args.bfile}.bed", n_samples, n_variants)
    log(f"Panel: {n_variants} SNPs x {n_samples} samples, {len(bim)} of them in the GWAS "
        f"[{time.time() - t0:.0f} s]")

    ga = pd.read_csv(args.annotation, sep="\t", header=None, usecols=[0, 1, 2, 3],
                     names=["gene", "chr", "start", "end"], dtype={"gene": str, "chr": str})
    ga = ga.drop_duplicates("gene", keep="first").set_index("gene")

    # (gene, SNP) pairs -> rows of bim (panel SNPs in the GWAS) in set order, repeats once
    sets = parse_annot(args.annot)
    lookup = pd.Index(bim.snp)
    genes, sizes, chunks, not_in_annotation = [], [], [], 0
    for gene, snps in sets.items():
        loc = lookup.get_indexer(snps)
        loc = pd.unique(loc[loc >= 0])
        if not len(loc):
            continue                                            # no SNP in the GWAS
        if gene not in ga.index:
            not_in_annotation += 1
            continue
        genes.append(gene)
        chunks.append(loc.astype(np.int64))
        sizes.append(len(loc))
    del sets, lookup
    if not_in_annotation:
        log(f"Skipping {not_in_annotation} genes with SNPs that are not in {args.annotation}")
    indices = np.concatenate(chunks) if chunks else np.empty(0, dtype=np.int64)
    del chunks

    # Only the SNPs of the sets from here on: local index = rank among them (panel order)
    needed, indices = np.unique(indices, return_inverse=True)
    bim = bim.iloc[needed].reset_index(drop=True)
    g = g.iloc[needed].reset_index(drop=True)
    rows = bim.row.to_numpy(np.int64)
    freq, missing, poly = bed.snp_stats(rows)
    panel_freq = freq if args.bed_allele == "A1" else 1.0 - freq
    sign, aligned, filled = align_alleles(g.A1.to_numpy(), g.A2.to_numpy(), g.freq.to_numpy(),
                                          bim.A1.to_numpy(), bim.A2.to_numpy(), panel_freq)
    # Usable in every set: alleles aligned, frequency close to the panel's, and in the LD
    # step neither missing genotypes nor monomorphic
    usable = aligned & ~missing & poly
    z = np.where(usable, sign * g.beta.to_numpy(float) / g.se.to_numpy(float), np.nan)
    pval = np.where(usable, g.p.to_numpy(float), np.nan)
    log(f"{len(rows)} SNPs in the sets, {int(usable.sum())} usable: "
        f"{int(np.sum(sign == 0))} allele mismatches, "
        f"{int(np.sum((sign != 0) & ~aligned))} with |GWAS - panel frequency| > {MAX_FREQ_DIFF}, "
        f"{int((aligned & missing).sum())} with missing genotypes, "
        f"{int((aligned & ~missing & ~poly).sum())} monomorphic dropped; "
        f"{int(filled.sum())} missing GWAS frequencies taken from the panel [{time.time() - t0:.0f} s]")
    del g, freq, panel_freq, sign, aligned

    # SNP_start / SNP_end: the set's SNPs with the smallest / largest base-pair position,
    # regardless of chromosome (as the R driver wrote it), ties broken by id
    names = bim.snp.to_numpy(dtype=object)
    m = len(names)
    id_rank = np.empty(m, dtype=np.int64)
    id_rank[np.argsort(names, kind="stable")] = np.arange(m)
    rank = np.empty(m, dtype=np.int64)
    rank[np.lexsort((id_rank, bim.pos.to_numpy()))] = np.arange(m)
    del id_rank, bim

    # Drop unusable SNPs from the sets, then sets left empty
    keep = usable[indices]
    seg = np.repeat(np.arange(len(genes)), sizes)
    sizes = np.bincount(seg[keep], minlength=len(genes))
    indices = indices[keep]
    no_usable = [gene for gene, k in zip(genes, sizes) if k == 0]
    if no_usable:
        log(f"Skipping {len(no_usable)} genes without a usable SNP (all fail the allele / "
            f"frequency / genotype checks): " + ", ".join(no_usable[:10])
            + (" ..." if len(no_usable) > 10 else ""))
    indptr = np.concatenate([[0], np.cumsum(sizes)])
    log(f"Scoring {int(np.sum(sizes > 0))} genes over {len(indices)} SNP-gene pairs with "
        f"{args.threads} worker(s) [{time.time() - t0:.0f} s]")

    S.update(indices=indices, indptr=indptr, bed=bed, rows=rows, z=z, p=pval,
             rank=rank, prop=args.prop, r2=args.fastbat_r2, genes=genes)
    # Largest sets first: they dominate the run time and would otherwise finish last
    order = [gi for gi in np.argsort(-sizes, kind="stable").tolist() if sizes[gi] > 0]
    results = {}
    if args.threads <= 1 or len(genes) < 2:
        for gi in order:
            r = score_gene(gi)
            if r is not None:
                results[r[0]] = r
    else:
        with mp.get_context("fork").Pool(args.threads) as pool:
            for r in pool.imap_unordered(score_gene, order, chunksize=1):
                if r is not None:
                    results[r[0]] = r

    n_ties = 0
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for gi, gene in enumerate(genes):
            if gi not in results:
                continue
            _, n, i_start, i_end, i_top, ties, k, stat, p_mbat, fb_stat, p_fb = results[gi]
            n_ties += ties > 1
            a = ga.loc[gene]
            chrom = int(a.chr) if str(a.chr).isdigit() else a.chr
            vals = [gene, chrom, int(a.start), int(a.end), n, names[i_start], names[i_end],
                    names[i_top], float(pval[i_top]), k, stat, acat([p_fb, p_mbat]), p_mbat,
                    fb_stat, p_fb]
            out.write("\t".join(v if isinstance(v, str) else fmt(v) for v in vals) + "\n")
    failed = int(np.sum(sizes > 0)) - len(results)
    log(f"Wrote {len(results)} gene results to {args.out} ({failed} failed, "
        f"{n_ties} with a tied top SNP, first in panel order kept) [{time.time() - t0:.0f} s]")
    if not results:
        raise SystemExit(f"ERROR: no gene of {args.annot} could be scored")


if __name__ == "__main__":
    main()
