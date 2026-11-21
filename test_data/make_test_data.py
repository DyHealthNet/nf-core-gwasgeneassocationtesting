#!/usr/bin/env python3
"""Create the small test dataset of the pipeline (used by conf/test.config).

Takes the first N SNPs of the AFib GWAS and reduces the reference panel and the
gene annotation to them. All outputs are written next to this script:

  gwas/afib_first<N>.tbl                       GWAS: header + first N rows, lines unchanged
  reference/EUR/EUR.{bed,bim,fam}              1000G EUR panel with only the GWAS SNPs
                                               (bfile_dir and bim_file of the test profile;
                                               the folder holds nothing else because the
                                               pipeline globs bfile_dir/*.{bed,bim,fam})
  reference/gencode.v19.annotation_subset.gtf  every GTF line (gene, transcript, exon, ...) of
                                               the genes overlapping the GWAS region +- window

With the defaults (N = 10000) the GWAS covers chr1:10,583-1,305,096 (GRCh37).

Steps (each one is labelled FROM -> TO in the code):
  1   full AFib GWAS                        -> gwas/afib_first<N>.tbl
  2a  GWAS subset + EUR.bim                 -> panel IDs of the GWAS SNPs (in memory)
  2b  EUR.{bed,bim,fam}                     -> reference/EUR/EUR.{bed,bim,fam}
  3   GTF + region of the GWAS SNPs         -> reference/gencode.v19.annotation_subset.gtf

GWAS SNPs are matched to the panel on chromosome, position and allele pair (either
order), not on the ID: the panel names variants chr:pos:A1:A2, the GWAS chr:pos_A/B.

Usage:
  ./make_test_data.py [--gwas FILE] [--panel PREFIX] [--gtf FILE]
                      [--n-snps 10000] [--gene-window 100000]

Needs plink 1.9 on PATH (with ~24 GB of memory: plink stores every ID of the full
25 M-variant panel at the length of the longest one) and Python >= 3.9, standard
library only. Runs in about one minute.
"""
import argparse
import itertools
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

DIR = Path(__file__).resolve().parent
DATA = Path("/nfs/data/DyHealthNet/gwasgeneassociationtesting")
DEFAULT_GWAS = DATA / "GWAS_examples/nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics-with-ref-alt.tbl"
DEFAULT_PANEL = DATA / "1000Genomes/EUR/EUR"
DEFAULT_GTF = DATA / "GENCODE/gencode.v19.annotation.gtf"

GENE_ID = re.compile(r'gene_id "([^"]+)"')


# ---- helpers -----------------------------------------------------------------
def die(msg):
    sys.exit(f"ERROR: {msg}")


def run(cmd):
    try:
        subprocess.run([str(c) for c in cmd], check=True)
    except subprocess.CalledProcessError as e:
        die(f"{cmd[0]} failed (exit {e.returncode}): {' '.join(map(str, cmd))}")


def allele_key(chrom, pos, a, b):
    """chr:pos:A:B with the allele pair sorted, so either allele order matches."""
    return f"{chrom}:{pos}:{a}:{b}" if a < b else f"{chrom}:{pos}:{b}:{a}"


def count_lines(path):
    with open(path, "rb") as f:
        return sum(1 for _ in f)


# =============================================================================
# STEP 1  GWAS: full file -> first N SNPs
#   FROM  nielsen-...-AFib-gwas-summary-statistics-with-ref-alt.tbl
#   TO    gwas/afib_first<N>.tbl   (header + first N rows, lines unchanged)
# =============================================================================
def subset_gwas(gwas, n, out):
    with open(gwas, "rb") as fin, open(out, "wb") as fout:
        fout.writelines(itertools.islice(fin, n + 1))


# =============================================================================
# STEP 2a  GWAS subset + panel .bim -> panel IDs of the GWAS SNPs
#   FROM  gwas/afib_first<N>.tbl   (tab-separated; columns CHR, POS_GRCh37, A1, A2)
#         EUR.bim
#   TO    in memory: panel IDs, and per chromosome the (min, max) GWAS position
# =============================================================================
def match_gwas_to_panel(gwas_subset, bim):
    keys = set()
    region = {}  # chr -> [min pos, max pos] of the GWAS SNPs
    with open(gwas_subset) as f:
        header = f.readline().rstrip("\n").split("\t")
        col = {}
        for i, name in enumerate(header):
            col.setdefault(name, i)  # first occurrence: the file has CHR twice
        for need in ("CHR", "POS_GRCh37", "A1", "A2"):
            if need not in col:
                die(f"GWAS column {need} missing (header: {header})")
        for line in f:
            x = line.rstrip("\n").split("\t")
            chrom, pos = x[col["CHR"]], x[col["POS_GRCh37"]]
            keys.add(allele_key(chrom, pos, x[col["A1"]].upper(), x[col["A2"]].upper()))
            r = region.setdefault(chrom, [int(pos), int(pos)])
            r[0], r[1] = min(r[0], int(pos)), max(r[1], int(pos))

    panel_ids, done = [], set()
    with open(bim) as f:
        for line in f:
            chrom, snp, _cm, pos, a, b = line.split()
            if chrom not in region:
                continue
            k = allele_key(chrom, pos, a, b)
            if k in keys and k not in done:
                done.add(k)
                panel_ids.append(snp)
    return panel_ids, region


# =============================================================================
# STEP 2b  Reference panel: full panel -> GWAS SNPs only
#   FROM  EUR.{bed,bim,fam}                (1000G EUR, 503 people, ~25 M variants)
#   TO    reference/EUR/EUR.{bed,bim,fam}
# =============================================================================
def subset_panel(panel, panel_ids, tmp, out_prefix):
    snps = tmp / "snps"
    snps.write_text("".join(f"{s}\n" for s in panel_ids))
    run(["plink", "--bfile", panel, "--extract", snps, "--make-bed",
         "--memory", "24000", "--out", out_prefix, "--silent"])
    for extra in (".log", ".nosex"):  # keep only .bed/.bim/.fam in the folder
        Path(f"{out_prefix}{extra}").unlink(missing_ok=True)


# =============================================================================
# STEP 3  Gene annotation: full GTF -> genes of the GWAS region
#   FROM  gencode.v19.annotation.gtf   (GENCODE v19, GRCh37)
#   TO    reference/gencode.v19.annotation_subset.gtf
#         (comment header + every line of the genes overlapping
#          [min GWAS pos - window, max GWAS pos + window]; lines unchanged)
# Genes without SNPs inside the region are kept on purpose, so the pipeline is also
# tested on genes it cannot score.
# Reads the GTF twice: pass 1 picks the genes, pass 2 writes their lines.
# =============================================================================
def subset_gtf(gtf, region, window, out):
    keep = set()
    with open(gtf) as f:  # pass 1: pick genes
        for line in f:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            x = line.split("\t", 8)
            chrom = x[0].removeprefix("chr")
            if x[2] != "gene" or chrom not in region:
                continue
            lo, hi = region[chrom]
            if int(x[3]) <= hi + window and int(x[4]) >= lo - window:
                m = GENE_ID.search(x[8])
                if m:
                    keep.add(m.group(1))

    with open(gtf) as fin, open(out, "w") as fout:  # pass 2: write their lines
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            x = line.split("\t", 8)
            m = GENE_ID.search(x[8]) if len(x) == 9 else None
            if m and m.group(1) in keep:
                fout.write(line)
    return len(keep)


# ---- main --------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gwas", default=DEFAULT_GWAS, help=f"full GWAS (default {DEFAULT_GWAS})")
    p.add_argument("--panel", default=DEFAULT_PANEL, help=f"plink prefix of the full panel (default {DEFAULT_PANEL})")
    p.add_argument("--gtf", default=DEFAULT_GTF, help=f"full GTF (default {DEFAULT_GTF})")
    p.add_argument("--n-snps", type=int, default=10000, help="number of GWAS rows to keep (default 10000)")
    p.add_argument("--gene-window", type=int, default=100000,
                   help="bp added on both sides of the GWAS region when picking genes (default 100000)")
    return p.parse_args()


def main():
    a = parse_args()
    if not shutil.which("plink"):
        die("plink (1.9) not found on PATH")

    gwas_out = DIR / "gwas" / f"afib_first{a.n_snps}.tbl"
    panel_out = DIR / "reference" / "EUR" / "EUR"
    gtf_out = DIR / "reference" / "gencode.v19.annotation_subset.gtf"
    for p in (gwas_out, panel_out, gtf_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    subset_gwas(a.gwas, a.n_snps, gwas_out)                                   # 1
    print(f"GWAS:  {count_lines(gwas_out) - 1} SNPs -> {gwas_out.relative_to(DIR)}")

    panel_ids, region = match_gwas_to_panel(gwas_out, f"{a.panel}.bim")      # 2a
    with tempfile.TemporaryDirectory() as tmp:
        subset_panel(a.panel, panel_ids, Path(tmp), panel_out)               # 2b
    print(f"Panel: {count_lines(f'{panel_out}.bim')} of {count_lines(gwas_out) - 1} GWAS SNPs found "
          f"-> {panel_out.relative_to(DIR)}.{{bed,bim,fam}}")

    n_genes = subset_gtf(a.gtf, region, a.gene_window, gtf_out)              # 3
    regions = ", ".join(f"chr{c}:{lo:,}-{hi:,}" for c, (lo, hi) in region.items())
    print(f"Genes: {n_genes} genes overlapping {regions} +-{a.gene_window:,} bp -> {gtf_out.relative_to(DIR)}")


if __name__ == "__main__":
    main()
