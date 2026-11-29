#!/usr/bin/env python3
"""Build the gene list and the SNP list for the reduced VEGAS2 reference panel.

Called by the VEGAS2_MAPPING_CONVERTER module, which then runs `plink --extract
<prefix>.snplist` to write the reduced reference panel for vegas2v2 -custom.
All outputs are written to the current directory (the Nextflow task directory):

  <prefix>.snplist   one panel SNP ID per line (GWAS SNPs found in the panel, chr 1-22)
  <prefix>.glist     -glist: "chr start stop gene_id", space-separated, one line per
                     gene; gene_id is the Ensembl ID without version

The GWAS SNPs come from the -snpandp of vegas2_gwas_converter.py (VEGAS2_GWAS_CONVERTER),
which converts the raw GWAS and already gives every SNP the panel's id.

Why the panel is reduced: in -custom mode vegas2v2 runs `plink --bfile <panel> ...`
once per gene on the panel it is given. With the full 1000G EUR panel (~25 M
variants) plink re-reads the whole .bim on every call, which takes hours regardless
of the GWAS size. Restricting the panel to the GWAS SNPs removes that cost.

Why the gene list is reduced: genes without any GWAS SNP within +-window bp are left
out, so vegas2v2 does not spend a plink call on genes it cannot score.

Steps (each one is labelled FROM -> TO in the code):
  1  -snpandp of VEGAS2_GWAS_CONVERTER     -> GWAS SNP IDs (in memory)
  2  GWAS SNP IDs + panel .bim             -> <prefix>.snplist
  3  GTF + positions of the matched SNPs   -> <prefix>.glist

Input formats:
  --snpandp  output of VEGAS2_GWAS_CONVERTER: "SNP P", space-separated, no header; SNP
             IDs are already the panel's IDs, so they are matched by ID
  --bim   plink .bim of the reference panel (chr, ID, cM, pos, A1, A2)
  --gtf   GENCODE GTF (GRCh37 for the 1000G EUR panel); only "gene" lines are used

Only chromosomes 1-22 are kept (vegas2v2 scores autosomes only).
--window must equal the -upper/-lower values passed to vegas2v2.

Usage:
  vegas2_mapping_converter.py --snpandp trait.snpandp --bim EUR.bim --gtf gencode.gtf \
      --prefix trait [--window 0] [--genes genes.txt]

Python 3 standard library only.
"""
import argparse
import bisect
import re
import sys

AUTOSOME = re.compile(r"[1-9]|1[0-9]|2[0-2]")
GENE_ID = re.compile(r'gene_id "([^"]+)"')


# ---- helpers -----------------------------------------------------------------
def die(msg):
    sys.exit(f"ERROR: {msg}")


def strip_version(gene):
    """ENSG00000223972.4 -> ENSG00000223972"""
    return re.sub(r"\.[0-9]+$", "", gene)


# =============================================================================
# STEP 1  -snpandp -> GWAS SNP IDs
#   FROM  <trait>.snpandp   (VEGAS2_GWAS_CONVERTER output: "SNP P", no header)
#   TO    in memory: set of SNP IDs with a non-empty P
# --max-snps (quick tests) is applied by vegas2_gwas_converter.py, so every line is read.
# =============================================================================
def read_snpandp_ids(snpandp):
    ids = set()
    with open(snpandp) as f:
        for line in f:
            x = line.split()
            if len(x) >= 2 and x[1]:
                ids.add(x[0])
    return ids


# =============================================================================
# STEP 2  GWAS SNP IDs + panel .bim -> SNP list for plink
#   FROM  GWAS SNP IDs of step 1, <panel>.bim
#   TO    <prefix>.snplist  (panel IDs, for `plink --extract`)
#         in memory: {chr: sorted positions of the matched SNPs}, for step 3
# SNPs are written in .bim order; SNPs not in the panel or not on chr 1-22 are dropped.
# =============================================================================
def match_to_panel(ids, bim, snplist_out):
    positions = {}
    done = set()
    with open(bim) as f, open(snplist_out, "w") as f_list:
        for line in f:
            x = line.split()
            chrom, snp, pos = x[0], x[1], x[3]
            if snp not in ids or snp in done or not AUTOSOME.fullmatch(chrom):
                continue
            done.add(snp)
            f_list.write(f"{snp}\n")
            positions.setdefault(chrom, []).append(int(pos))
    for pos in positions.values():
        pos.sort()
    return positions, len(done)


# =============================================================================
# STEP 3  GTF -> VEGAS2 gene list
#   FROM  GENCODE GTF ("gene" lines), SNP positions of step 2
#   TO    <prefix>.glist  (-glist: "chr start stop gene_id", single spaces)
# A gene is kept if it lies on chr 1-22, has >= 1 matched SNP within
# [start - window, end + window] and, with --genes, is in the gene list;
# chr without "chr", gene_id without version.
# =============================================================================
def read_gene_list(path):
    """Ensembl gene IDs (first column, '#' lines and blanks skipped), without version"""
    genes = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                genes.add(strip_version(line.split()[0]))
    if not genes:
        die(f"no gene IDs in {path}")
    return genes


def write_glist(gtf, positions, window, out, keep=None):
    n = 0
    with open(gtf) as fin, open(out, "w") as fout:
        for line in fin:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            x = line.split("\t", 8)
            if len(x) < 9 or x[2] != "gene":
                continue
            chrom = x[0].removeprefix("chr")
            if chrom not in positions:  # only autosomes with matched SNPs are in positions
                continue
            start, end = int(x[3]), int(x[4])
            pos = positions[chrom]
            i = bisect.bisect_left(pos, start - window)
            if i == len(pos) or pos[i] > end + window:
                continue
            m = GENE_ID.search(x[8])
            if not m:
                continue
            gene = strip_version(m.group(1))
            if keep is not None and gene not in keep:
                continue
            fout.write(f"{chrom} {start} {end} {gene}\n")
            n += 1
    return n


# ---- main --------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--snpandp", required=True, help="-snpandp of VEGAS2_GWAS_CONVERTER (SNP P, no header)")
    p.add_argument("--bim", required=True, help="reference panel .bim")
    p.add_argument("--gtf", required=True, help="gene annotation GTF (GENCODE)")
    p.add_argument("--prefix", required=True, help="prefix of the output files")
    p.add_argument("--window", type=int, default=0,
                   help="gene window in bp; must equal vegas2v2 -upper/-lower (default 0)")
    p.add_argument("--genes", default=None,
                   help="optional gene list (Ensembl IDs, one per line); only these genes go into the -glist")
    a = p.parse_args()
    if a.window < 0:
        die("--window must be >= 0")
    return a


def main():
    a = parse_args()

    ids = read_snpandp_ids(a.snpandp)                                           # 1
    if not ids:
        die(f"no SNPs read from {a.snpandp}")

    snplist, glist = f"{a.prefix}.snplist", f"{a.prefix}.glist"
    positions, n_matched = match_to_panel(ids, a.bim, snplist)                  # 2
    if n_matched == 0:
        die("no GWAS SNP found in the reference panel (SNP IDs must match the .bim IDs)")
    print(f"SNPs:  {n_matched} of {len(ids)} GWAS SNPs on chr 1-22 found in the panel -> {snplist}")

    keep = read_gene_list(a.genes) if a.genes else None
    n_genes = write_glist(a.gtf, positions, a.window, glist, keep)              # 3
    if n_genes == 0:
        die("no gene has a GWAS SNP within the window")
    print(f"Genes: {n_genes} genes with >= 1 SNP within +-{a.window} bp -> {glist}")


if __name__ == "__main__":
    main()
