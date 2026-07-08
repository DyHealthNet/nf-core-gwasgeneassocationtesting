#!/usr/bin/env python3
"""Convert a MAGMA ``.annot`` file into a GCTA set-list.

GCTA's set-based fastBAT / mBAT-combo (``--fastBAT-set-list``) takes an explicit
set of SNPs per gene instead of gene coordinates, so it includes the distal
eQTL / Hi-C SNPs that a positional window (``--mBAT-gene-list``) would miss. The
LD between the listed SNPs is computed from the reference genotypes, so distance
to the gene body is irrelevant.

Input ``.annot`` line:  ``gene_id <tab> chr:start:end <tab> snp1 <tab> snp2 ...``
(``#`` comment lines are skipped).

Output GCTA set format::

    ENSG001
    1:1500:A:G
    1:1600:T:C
    END

    ENSG002
    ...
    END
"""
import argparse
import math


def parse_args():
    p = argparse.ArgumentParser(description="Convert a MAGMA .annot to a GCTA set-list.")
    p.add_argument("--annot", required=True, help="Input MAGMA .annot file.")
    p.add_argument("--output", required=True, help="Output GCTA set-list file (or prefix when chunking).")
    p.add_argument("--ma", default=None,
                   help="Optional GCTA .ma file. If given, each gene set is restricted to SNPs "
                        "present in the .ma, and sets left with fewer than --min-snps SNPs are "
                        "dropped. This is REQUIRED in practice: GCTA fastBAT throws std::bad_alloc "
                        "during LD pruning on any set with zero GWAS-matched SNPs, which crashes the "
                        "entire chunk. Filtering here removes those 'dead' sets up front.")
    p.add_argument("--min-snps", type=int, default=1,
                   help="With --ma, drop any set left with fewer than this many SNPs (default 1).")
    p.add_argument("--chunk-size", type=int, default=0,
                   help="Split into chunks of this many genes. 0 = no chunking (single file).")
    p.add_argument("--max-snps", type=int, default=0,
                   help="(Deprecated) Split by unique SNP count. Use --max-entries instead.")
    p.add_argument("--max-entries", type=int, default=0,
                   help="Split by total SNP-set pair count: start a new chunk when adding "
                        "the next gene would push the running total (gene set size sum) above "
                        "this limit. GCTA fastBAT allocates an LD matrix proportional to the "
                        "square of this count, so this is the correct metric to bound. "
                        "Takes precedence over --max-snps and --chunk-size. 0 = disabled.")
    return p.parse_args()


def load_ma_snps(ma_path):
    """Return the set of SNP IDs (first column) in a GCTA .ma file, skipping the header."""
    snps = set()
    with open(ma_path) as fin:
        next(fin, None)  # header
        for line in fin:
            sid = line.split(None, 1)[0] if line.strip() else ""
            if sid:
                snps.add(sid)
    return snps


def iter_sets(annot_path, keep=None, min_snps=1):
    """Yield (gene, [snps]) for each gene in the .annot file.

    If ``keep`` is given (a set of SNP IDs), each gene's SNPs are filtered to that
    set and genes left with fewer than ``min_snps`` SNPs are skipped. This drops
    the sets that would otherwise make GCTA fastBAT abort with std::bad_alloc.
    """
    for line in open(annot_path):
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 3:
            continue
        gene = fields[0]
        snps = [s for s in fields[2:] if s]
        if keep is not None:
            snps = [s for s in snps if s in keep]
            if len(snps) < min_snps:
                continue
        elif not snps:
            continue
        yield gene, snps


def write_chunk(path, gene_snps_pairs):
    n_snps = 0
    with open(path, "w") as fout:
        for gene, snps in gene_snps_pairs:
            fout.write(gene + "\n")
            for snp in snps:
                fout.write(snp + "\n")
                n_snps += 1
            fout.write("END\n\n")
    return n_snps


def make_entry_chunks(sets, max_entries):
    """Yield lists of (gene, snps), each with at most max_entries total SNP-set pairs.

    GCTA fastBAT's LD pruning step allocates a matrix of size n_entries² × 8 bytes,
    where n_entries is the count of (SNP, gene-set) pairs found in the BED file.
    Chunking by unique SNPs does not control this — a SNP appearing in k gene sets
    contributes k entries. This function limits the total entry count directly.

    A single gene whose SNPs alone exceed the limit is emitted as its own chunk
    rather than being silently dropped.
    """
    chunk = []
    total = 0
    for gene, snps in sets:
        n = len(snps)
        if chunk and total + n > max_entries:
            yield chunk
            chunk = [(gene, snps)]
            total = n
        else:
            chunk.append((gene, snps))
            total += n
    if chunk:
        yield chunk


def make_snp_chunks(sets, max_snps):
    """Yield lists of (gene, snps), each with at most max_snps unique SNPs."""
    chunk = []
    seen = set()
    for gene, snps in sets:
        new_unique = [s for s in snps if s not in seen]
        if chunk and len(seen) + len(new_unique) > max_snps:
            yield chunk
            chunk = [(gene, snps)]
            seen = set(snps)
        else:
            chunk.append((gene, snps))
            seen.update(new_unique)
    if chunk:
        yield chunk


def main():
    args = parse_args()
    keep = None
    if args.ma:
        keep = load_ma_snps(args.ma)
        print(f"Loaded {len(keep)} SNPs from {args.ma}; sets will be filtered to these "
              f"(dropping any left with < {args.min_snps} SNP).")
    sets = list(iter_sets(args.annot, keep=keep, min_snps=args.min_snps))
    n_sets = len(sets)
    if keep is not None:
        print(f"{n_sets} sets retained after filtering to GWAS SNPs.")

    if args.max_entries > 0:
        chunks = list(make_entry_chunks(sets, args.max_entries))
        pad = len(str(len(chunks) - 1))
        total_snps = 0
        for i, chunk in enumerate(chunks):
            path = f"{args.output}.chunk_{str(i).zfill(pad)}.txt"
            n_snps = write_chunk(path, chunk)
            total_snps += n_snps
            unique = len({s for _, snps in chunk for s in snps})
            print(f"  chunk {i}: {len(chunk)} sets, {unique} unique SNPs, {n_snps} SNP entries -> {path}")
        print(f"Wrote {len(chunks)} chunks ({n_sets} sets, {total_snps} gene-SNP pairs) with prefix {args.output}")
    elif args.max_snps > 0:
        chunks = list(make_snp_chunks(sets, args.max_snps))
        pad = len(str(len(chunks) - 1))
        total_snps = 0
        for i, chunk in enumerate(chunks):
            path = f"{args.output}.chunk_{str(i).zfill(pad)}.txt"
            n_snps = write_chunk(path, chunk)
            total_snps += n_snps
            unique = len({s for _, snps in chunk for s in snps})
            print(f"  chunk {i}: {len(chunk)} sets, {unique} unique SNPs, {n_snps} SNP entries -> {path}")
        print(f"Wrote {len(chunks)} chunks ({n_sets} sets, {total_snps} gene-SNP pairs) with prefix {args.output}")
    elif args.chunk_size <= 0:
        n_snps = write_chunk(args.output, sets)
        print(f"Wrote {n_sets} sets ({n_snps} gene-SNP pairs) to {args.output}")
    else:
        n_chunks = math.ceil(n_sets / args.chunk_size)
        pad = len(str(n_chunks - 1))
        total_snps = 0
        for i in range(n_chunks):
            chunk = sets[i * args.chunk_size:(i + 1) * args.chunk_size]
            path = f"{args.output}.chunk_{str(i).zfill(pad)}.txt"
            n_snps = write_chunk(path, chunk)
            total_snps += n_snps
            print(f"  chunk {i}: {len(chunk)} sets, {n_snps} SNP entries -> {path}")
        print(f"Wrote {n_chunks} chunks ({n_sets} sets, {total_snps} gene-SNP pairs) with prefix {args.output}")


if __name__ == "__main__":
    main()
