#!/usr/bin/env python3
"""Gene scores, mapping statistics and run metadata as the Parquet bundle for report_app/"""

import argparse
import datetime as dt
import json
import multiprocessing as mp
import pickle
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

from utils.utils import build_strategy_name, drop_uniform_hic_anchor, split_tool_id, tool_label

SCHEMA_VERSION = 1
MAPPING_PARAM_COLS = [
    "pos_up", "pos_down",
    "eqtl_tissue", "eqtl_pval", "eqtl_tss",
    "hic_file", "hic_dist", "hic_score", "hic_up", "hic_down", "hic_res", "hic_anchor",
    "tom_expr", "tom_threshold", "tom_beta",
    # Samplesheet column score_genes (name of the gene list): rows that differ only in it are
    # separate mappings
    "score_genes",
]
GENE_SNPS_ROW_GROUP = 500_000
# Bit per mapping source in gene_snps.parquet's `source`
SOURCE_BITS = {"positional_mapping_id": 1, "eqtl_mapping_id": 2, "hic_mapping_id": 4, "tom_mapping_id": 8}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True, type=Path, help="magma_analyses_manifest.csv")
    p.add_argument("--merge-manifest", type=Path,
                   help="merged_mappings_manifest.csv: the pos / eQTL / Hi-C / TOM mapping of each mapping_id")
    p.add_argument("--sources-dir", type=Path,
                   help="Per-source mapping pickles (<source_id>.pkl). With --snp-lists, gene_snps.parquet "
                        "records which source linked each SNP")
    p.add_argument("--hic-regions-dir", type=Path,
                   help="<hic_id>.regions.tsv files (SNP2GENE_HIC): written to hic_regions.parquet")
    p.add_argument("--scores-dir", required=True, type=Path, action="append",
                   help="Directory with *.genes.out files (repeatable)")
    p.add_argument("--annots-dir", required=True, type=Path, help="Directory with <mapping_id>.annot files")
    p.add_argument("--gene-annotation", required=True, type=Path,
                   help="gene_annotation.tsv: gene, chr, start, end, strand, symbol")
    p.add_argument("--gene-types", type=Path,
                   help="gene_types.tsv: gene, gene_type (for the report's protein-coding filter)")
    p.add_argument("--samplesheet", type=Path,
                   help="Used to derive the GWAS of each trait when the manifest has no 'gwas' column")
    p.add_argument("--tissue-map", type=Path, help="YAML mapping tissue name -> tissue group")
    p.add_argument("--order", type=Path,
                   help="report_order.csv (analysis_id, sheet_row): the samplesheet row of each analysis, for "
                        "the report's samplesheet order. Without it the report falls back to its other orders")
    p.add_argument("--gene-exons", type=Path,
                   help="gene_exons.tsv: gene, chr, start, end, strand (merged exons; for the locus plot)")
    p.add_argument("--snp-lists", action="store_true",
                   help="Also write gene_snps.parquet (every gene-SNP pair; large)")
    p.add_argument("--gwas-dir", type=Path,
                   help="Directory with the converted <gwas_key>.pval files (SNP, P; MAGMA_PASCALX_BASELINE_GWAS_CONVERTER). With --snp-lists, "
                        "writes snp_pvalues.parquet: the p-value of every mapped SNP, per trait")
    p.add_argument("--bim", type=Path,
                   help="PLINK .bim of the SNP ids. With --snp-lists, writes snp_positions.parquet for mapped SNPs "
                        "whose id is not CHR:POS:... (e.g. rsIDs), so the locus plot can place them")
    p.add_argument("--workers", type=int, default=1,
                   help="Parallel processes for the .annot files and source pickles (memory grows with it)")
    p.add_argument("--pipeline-version", default="unknown")
    p.add_argument("--outdir", required=True, type=Path)
    return p.parse_args()


# --------------------------------------------------------------------------- #
# Statistics helpers
# --------------------------------------------------------------------------- #

def norm_isf(p):
    """Inverse survival function of the standard normal (Acklam's approximation, |err| < 1.2e-9)"""
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549671010173382e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    q = np.clip(np.asarray(p, dtype=float), 1e-300, 1 - 1e-16)  # upper-tail prob
    x = np.empty_like(q)
    lo = q < 0.02425
    hi = q > 1 - 0.02425
    mid = ~(lo | hi)
    r = np.sqrt(-2 * np.log(q[lo]))
    x[lo] = (((((c[0] * r + c[1]) * r + c[2]) * r + c[3]) * r + c[4]) * r + c[5]) / \
            ((((d[0] * r + d[1]) * r + d[2]) * r + d[3]) * r + 1)
    r = np.sqrt(-2 * np.log(1 - q[hi]))
    x[hi] = -(((((c[0] * r + c[1]) * r + c[2]) * r + c[3]) * r + c[4]) * r + c[5]) / \
             ((((d[0] * r + d[1]) * r + d[2]) * r + d[3]) * r + 1)
    s = q[mid] - 0.5
    r = s * s
    x[mid] = -(((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * s / \
              (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)
    return x


def lambda_gc(pvals):
    """Genomic inflation: median 1-df chi-square of the p-values over its null median"""
    p = pvals[np.isfinite(pvals) & (pvals > 0) & (pvals <= 1)]
    if p.size == 0:
        return np.nan
    chisq = norm_isf(p / 2) ** 2
    return float(np.median(chisq) / 0.4549364231195724)


# --------------------------------------------------------------------------- #
# Run metadata
# --------------------------------------------------------------------------- #

def file_stem(name):
    return re.sub(r"\.(txt|tsv|csv|tbl)(\.gz)?$", "", Path(name).name)


def gwas_lookup(samplesheet):
    """gwas_phenocode -> GWAS name (gwas_label if set, else the GWAS file stem)"""
    ss = pd.read_csv(samplesheet, dtype=str)
    label = ss["gwas_label"] if "gwas_label" in ss else pd.Series("", index=ss.index)
    label = label.fillna("").str.strip()
    names = label.where(label != "", ss["gwas_file"].map(file_stem))
    return dict(zip(ss["gwas_phenocode"], names))


def mapping_type(row):
    parts = []
    if pd.notna(row.get("pos_up")):
        parts.append("Positional")
    if pd.notna(row.get("eqtl_tissue")):
        parts.append("eQTL")
    if pd.notna(row.get("hic_file")):
        parts.append("Hi-C")
    if pd.notna(row.get("tom_expr")):
        parts.append("TOM")
    return "+".join(parts) or "unmapped"


def tissue_of(row):
    names = [str(row[c]) for c in ("eqtl_tissue", "hic_file") if pd.notna(row.get(c))]
    return " / ".join(names) if names else "none"


def unique_mapping_labels(man, labels):
    """One label per mapping_id: mappings sharing a label get the settings in which they differ appended
    (e.g. "U0D0 EQTL Cortex (eqtl_pval 0.01)"), else their id. The app keys tables and plots by label"""
    labels = labels.copy()
    per_map = man.assign(_label=labels).drop_duplicates("mapping_id")
    for label, group in per_map.groupby("_label"):
        if len(group) < 2:
            continue
        differ = [c for c in MAPPING_PARAM_COLS if group[c].astype(str).nunique() > 1]
        for _, row in group.iterrows():
            extra = ", ".join(f"{c} {_fmt_value(row[c])}" for c in differ) or row["mapping_id"]
            labels[man["mapping_id"] == row["mapping_id"]] = f"{label} ({extra})"
    return labels


def _fmt_value(v):
    if pd.isna(v):
        return "none"
    return f"{v:g}" if isinstance(v, (int, float, np.floating)) else str(v)


def load_manifest(path, samplesheet, tissue_map):
    man = pd.read_csv(path)
    for col in MAPPING_PARAM_COLS:
        if col not in man:
            man[col] = np.nan
    man["hic_anchor"] = man["hic_anchor"].where(man["hic_file"].isna() | man["hic_anchor"].notna(), "promoter")
    man["analysis_hash"] = man["id"].str.rsplit("_", n=1).str[1]
    if "gwas_key" not in man:
        man["gwas_key"] = man["trait_id"]

    if "gwas" not in man:
        if samplesheet:
            lookup = gwas_lookup(samplesheet)
            man["gwas"] = man["trait_id"].map(lookup).fillna(man["trait_id"])
        else:
            man["gwas"] = man["trait_id"]

    man["mapping_type"] = man.apply(mapping_type, axis=1)
    man["mapping_label"] = unique_mapping_labels(
        man, drop_uniform_hic_anchor(man).apply(lambda r: build_strategy_name(r.to_dict()), axis=1))
    man["tissue"] = man.apply(tissue_of, axis=1)
    # eQTL + Hi-C rows can name one tissue group twice
    man["tissue_group"] = man["tissue"].map(lambda t: " / ".join(dict.fromkeys(
        tissue_map.get(part, part) for part in t.split(" / "))))
    man["pos_window"] = np.where(
        man["pos_up"].notna(),
        man["pos_up"].map(lambda v: f"{v / 1000:g}", na_action="ignore").astype(str) + "kb up / "
        + man["pos_down"].map(lambda v: f"{v / 1000:g}", na_action="ignore").astype(str) + "kb down",
        None)
    return man


def read_order(path):
    """analysis_id -> first samplesheet row (1-based; a duplicated row keeps its first place). Empty without a
    file, so `sheet_row` is then NaN everywhere"""
    if not path:
        return pd.Series(dtype=float)
    order = pd.read_csv(path)
    return order.groupby("analysis_id")["sheet_row"].min().astype(float)


# --------------------------------------------------------------------------- #
# Gene scores
# --------------------------------------------------------------------------- #

def read_scores(path):
    df = pd.read_csv(path, sep=r"\s+", comment="#")
    df = df.rename(columns=str.upper)
    for col in ("NSNPS", "ZSTAT", "P", "START", "STOP"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def collect_scores(score_files, manifest):
    by_hash = manifest.set_index("analysis_hash")
    runs, long_parts, coords = [], [], []
    unmatched = []
    for path in sorted(score_files):
        run_id = path.name.removesuffix(".genes.out")
        method, analysis_hash = split_tool_id(run_id)
        if analysis_hash not in by_hash.index:
            unmatched.append(path.name)
            continue
        meta = by_hash.loc[analysis_hash]
        df = read_scores(path)
        p = df["P"].to_numpy(dtype=float)
        n = int(np.isfinite(p).sum())
        bonf = 0.05 / n if n else np.nan
        runs.append({
            "run_id": run_id,
            "analysis_id": meta["id"],
            "method": method,
            "method_label": tool_label(method),
            "n_genes": n,
            "n_bonf": int((p < bonf).sum()) if n else 0,
            "n_nominal": int((p < 0.05).sum()),
            "min_p": float(np.nanmin(p)) if n else np.nan,
            "lambda_gc": lambda_gc(p),
        })
        long_parts.append(pd.DataFrame({
            "run_id": run_id,
            "gene": df["GENE"].astype(str),
            "nsnps": df["NSNPS"].astype("Int32"),
            "zstat": df["ZSTAT"].astype("float32"),
            "p": df["P"].astype("float64"),
        }))
        coords.append(df[["GENE", "CHR", "START", "STOP"]])
    if unmatched:
        sys.exit("ERROR: gene-score files with no manifest row: " + ", ".join(unmatched))

    runs = pd.DataFrame(runs)
    scores = pd.concat(long_parts, ignore_index=True)
    scores["run_id"] = scores["run_id"].astype("category")
    scores["gene"] = scores["gene"].astype("category")
    coords = pd.concat(coords, ignore_index=True).drop_duplicates("GENE")
    return runs, scores, coords


def build_genes(annotation_path, score_coords, types_path=None):
    ann = pd.read_csv(annotation_path, sep="\t", header=None, dtype=str,
                      names=["gene", "chr", "start", "end", "strand", "symbol"])
    extra = score_coords[~score_coords["GENE"].isin(ann["gene"])].rename(
        columns={"GENE": "gene", "CHR": "chr", "START": "start", "STOP": "end"})
    genes = pd.concat([ann, extra.astype(str)], ignore_index=True)
    genes["chr"] = genes["chr"].str.replace("^chr", "", regex=True)
    genes["start"] = pd.to_numeric(genes["start"], errors="coerce").astype("Int64")
    genes["end"] = pd.to_numeric(genes["end"], errors="coerce").astype("Int64")
    genes["symbol"] = genes["symbol"].fillna(genes["gene"])
    genes["gene_type"] = "unknown"
    if types_path:
        types = pd.read_csv(types_path, sep="\t", header=None, dtype=str, names=["gene", "gene_type"])
        genes["gene_type"] = genes["gene"].map(types.set_index("gene")["gene_type"]).fillna("unknown")
    return genes.drop_duplicates("gene").reset_index(drop=True)


# --------------------------------------------------------------------------- #
# Mappings
# --------------------------------------------------------------------------- #

def iter_annot(path):
    """Yield (gene, [snps]) per line of a MAGMA .annot file"""
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            snps = parts[2:]
            if len(snps) == 1 and " " in snps[0]:
                snps = snps[0].split()
            yield parts[0], snps


def pair_keys(genes, snps):
    """One uint64 hash per (gene, SNP) pair"""
    g = pd.util.hash_array(np.asarray(genes, dtype=object))
    s = pd.util.hash_array(np.asarray(snps, dtype=object))
    return g ^ (s * np.uint64(0x9E3779B97F4A7C15))


# Source id -> sorted pair keys; filled before the annot pool forks, so workers share it
SOURCE_KEYS = {}


def load_source_keys(path):
    """Sorted pair keys of one per-source pickle (gene -> SNPs)"""
    with open(path, "rb") as fh:
        data = pickle.load(fh)
    genes = [str(g) for g, snps in data.items() for _ in snps]
    snps = [s for v in data.values() for s in v]
    return path.stem, np.unique(pair_keys(genes, snps))


def source_mask(keys, sources):
    """SOURCE_BITS of each pair: which of the mapping's sources contain it"""
    mask = np.zeros(len(keys), dtype=np.uint8)
    for col, bit in SOURCE_BITS.items():
        ref = SOURCE_KEYS.get(sources.get(col), np.empty(0, dtype=np.uint64))
        if len(ref):
            idx = np.minimum(np.searchsorted(ref, keys), len(ref) - 1)
            mask[ref[idx] == keys] |= bit
    return mask


def pool_map(func, items, workers, ordered=True):
    """map / imap over a fork pool; in-process for one worker"""
    if workers <= 1 or len(items) <= 1:
        yield from map(func, items)
        return
    # maxtasksperchild=1: each task starts from a fresh fork, so worker memory does not pile up
    with mp.get_context("fork").Pool(min(workers, len(items)), maxtasksperchild=1) as pool:
        yield from (pool.imap if ordered else pool.imap_unordered)(func, items)


def scan_annot(task):
    """Stats, SNP hashes and (with part_path) the gene-SNP pair part file of one .annot"""
    path, part_path, sources, schema = task
    mapping_id = path.name.removesuffix(".annot")
    genes, counts, all_snps = [], [], []
    pair_genes = []
    for gene, snps in sorted(iter_annot(path), key=lambda r: r[0]):
        genes.append(gene)
        counts.append(len(snps))
        all_snps.extend(snps)
        if part_path is not None:
            pair_genes.extend([gene] * len(snps))
    counts = np.asarray(counts, dtype=np.int32)
    hashes = np.unique(pd.util.hash_array(np.asarray(all_snps, dtype=object)))
    stat = {
        "mapping_id": mapping_id,
        "n_genes": len(genes),
        "n_genes_with_snps": int((counts > 0).sum()),
        "n_snps": int(hashes.size),
        "n_pairs": int(counts.sum()),
        "snps_per_gene_median": float(np.median(counts)) if counts.size else np.nan,
        "snps_per_gene_mean": float(counts.mean()) if counts.size else np.nan,
        "snps_per_gene_max": int(counts.max()) if counts.size else 0,
    }
    n_unsourced, wrote = 0, False
    if part_path is not None and all_snps:
        cols = {"mapping_id": pa.array([mapping_id] * len(all_snps)).dictionary_encode(),
                "gene": pa.array(pair_genes),
                "snp": pa.array(all_snps)}
        if "source" in schema.names:
            mask = source_mask(pair_keys(pair_genes, all_snps), sources)
            n_unsourced = int((mask == 0).sum())
            cols["source"] = pa.array(mask)
        pq.write_table(pa.table(cols, schema=schema), part_path, compression="zstd",
                       row_group_size=GENE_SNPS_ROW_GROUP)
        wrote = True
    return mapping_id, genes, counts, hashes, stat, n_unsourced, wrote


def collect_mappings(annot_files, snp_lists_path=None, sources_of=None, sources_dir=None, workers=1):
    """sources_of: mapping_id -> {merge-manifest column: source id}; with sources_dir (per-source pickles)
    gene_snps.parquet gets a `source` bitmask (SOURCE_BITS) per pair. Returns also the hashes of all
    mapped SNPs"""
    annot_files = sorted(annot_files)
    mapping_ids = [p.name.removesuffix(".annot") for p in annot_files]
    source_files = {}
    if snp_lists_path is not None and sources_of and sources_dir and sources_dir.is_dir():
        source_files = {f.stem: f for f in sources_dir.glob("*.pkl")}
    with_source = bool(source_files)
    fields = [("mapping_id", pa.dictionary(pa.int32(), pa.string())),
              ("gene", pa.string()),
              ("snp", pa.string())]
    schema = pa.schema(fields + ([("source", pa.uint8())] if with_source else []))

    # Only the sources the mappings use, loaded in parallel before the annot pool forks
    needed = sorted({sid for m in mapping_ids for sid in sources_of.get(m, {}).values()} & set(source_files))
    SOURCE_KEYS.clear()
    SOURCE_KEYS.update(pool_map(load_source_keys, [source_files[sid] for sid in needed], workers,
                                ordered=False))

    gene_rows, stats, snp_sets, gene_sets = [], [], {}, {}
    writer = None
    with tempfile.TemporaryDirectory(prefix="gene_snps_parts_", dir=Path.cwd(),
                                     ignore_cleanup_errors=True) as tmp:
        tasks = [(path, Path(tmp) / f"{m}.parquet" if snp_lists_path is not None else None,
                  sources_of.get(m, {}), schema)
                 for path, m in zip(annot_files, mapping_ids)]
        # Ordered results: parts are appended in mapping order while later mappings still run
        for mapping_id, genes, counts, hashes, stat, n_unsourced, wrote in pool_map(scan_annot, tasks, workers):
            snp_sets[mapping_id] = hashes
            gene_sets[mapping_id] = set(genes)
            gene_rows.append(pd.DataFrame({"mapping_id": mapping_id, "gene": genes, "n_snps": counts}))
            stats.append(stat)
            if n_unsourced:
                print(f"[mapping] {mapping_id}: {n_unsourced} pairs in no source pickle", file=sys.stderr)
            if wrote:
                part = Path(tmp) / f"{mapping_id}.parquet"
                if writer is None:
                    writer = pq.ParquetWriter(snp_lists_path, schema, compression="zstd")
                # Own handle, closed before unlink: an open file on NFS leaves a .nfs* file behind
                with open(part, "rb") as fh:
                    pf = pq.ParquetFile(fh)
                    for i in range(pf.num_row_groups):
                        writer.write_table(pf.read_row_group(i).cast(schema), row_group_size=GENE_SNPS_ROW_GROUP)
                    del pf
                part.unlink()
            print(f"[mapping] {mapping_id}: {len(genes)} genes, {hashes.size} SNPs", flush=True)
    if writer is not None:
        writer.close()

    ids = sorted(snp_sets)
    overlap = []
    for i, a in enumerate(ids):
        for b in ids[i:]:
            snp_inter = np.intersect1d(snp_sets[a], snp_sets[b], assume_unique=True).size
            snp_union = snp_sets[a].size + snp_sets[b].size - snp_inter
            gene_inter = len(gene_sets[a] & gene_sets[b])
            gene_union = len(gene_sets[a] | gene_sets[b])
            row = {"snp_intersection": snp_inter, "gene_intersection": gene_inter,
                   "snp_jaccard": snp_inter / snp_union if snp_union else np.nan,
                   "gene_jaccard": gene_inter / gene_union if gene_union else np.nan}
            overlap.append({"mapping_a": a, "mapping_b": b, **row})
            if a != b:
                overlap.append({"mapping_a": b, "mapping_b": a, **row})

    mapped = (np.unique(np.concatenate(list(snp_sets.values()))) if snp_sets
              else np.empty(0, dtype=np.uint64))
    mapping_genes = pd.concat(gene_rows, ignore_index=True)
    mapping_genes["mapping_id"] = mapping_genes["mapping_id"].astype("category")
    mapping_genes["gene"] = mapping_genes["gene"].astype("category")
    return mapping_genes, pd.DataFrame(stats), pd.DataFrame(overlap), mapped


def build_exons(path, genes):
    ex = pd.read_csv(path, sep="\t", header=None, dtype=str, names=["gene", "chr", "start", "end", "strand"])
    ex = ex[ex["gene"].isin(set(genes["gene"]))]
    ex["start"] = ex["start"].astype("int64")
    ex["end"] = ex["end"].astype("int64")
    ex["gene"] = ex["gene"].astype("category")
    return ex[["gene", "start", "end"]].reset_index(drop=True)


def read_merge_manifest(path):
    """mapping_id -> {source column: source id}, SKIP_* left out"""
    if not path or not path.exists():
        return {}
    man = pd.read_csv(path, dtype=str)
    cols = [c for c in SOURCE_BITS if c in man]
    return {r["mapping_id"]: {c: r[c] for c in cols if isinstance(r[c], str) and not r[c].startswith("SKIP")}
            for _, r in man.iterrows()}


def build_hic_regions(regions_dir, genes):
    """Hi-C regions per (Hi-C mapping, gene) from the SNP2GENE_HIC regions tables, or None without any"""
    files = sorted(regions_dir.glob("*.regions.tsv")) if regions_dir and regions_dir.is_dir() else []
    parts = []
    for f in files:
        df = pd.read_csv(f, sep="\t", dtype={"gene_id": str, "chrom": str})
        df = df[df["gene_id"].isin(set(genes["gene"]))]
        parts.append(pd.DataFrame({"hic_id": f.name.removesuffix(".regions.tsv"), "gene": df["gene_id"],
                                   "chr": df["chrom"].str.replace("^chr", "", regex=True),
                                   "start": df["start"].astype("int64"), "end": df["end"].astype("int64")}))
    if not parts:
        return None
    out = pd.concat(parts, ignore_index=True)
    out["hic_id"] = out["hic_id"].astype("category")
    out["gene"] = out["gene"].astype("category")
    return out


def write_snp_positions(mapped, bim_path, out_path):
    """chr, pos of every mapped SNP whose id the app cannot parse as CHR:POS:...; False when there is none"""
    bim = pd.read_csv(bim_path, sep=r"\s+", header=None, usecols=[0, 1, 3], names=["chr", "snp", "pos"],
                      dtype={"chr": str, "snp": str, "pos": "int64"})
    bim = bim[np.isin(pd.util.hash_array(bim["snp"].to_numpy(dtype=object)), mapped)]
    parsable = pd.to_numeric(bim["snp"].str.split(":", n=2).str[1], errors="coerce").notna()
    bim = bim[~parsable].drop_duplicates("snp")
    if bim.empty:
        return False
    bim["chr"] = bim["chr"].str.replace("^chr", "", regex=True)
    bim[["snp", "chr", "pos"]].to_parquet(out_path, index=False, compression="zstd")
    print(f"[snp-positions] {len(bim)} SNPs without a CHR:POS id", flush=True)
    return True


def write_snp_pvalues(mapped, gwas_dir, gwas_keys, out_path):
    """GWAS p-value of every mapped SNP (mapped: sorted SNP hashes), one row per (GWAS, SNP)"""
    schema = pa.schema([("gwas_key", pa.dictionary(pa.int32(), pa.string())),
                        ("snp", pa.string()), ("p", pa.float64())])
    writer, n = None, 0
    for key in sorted(set(gwas_keys)):
        path = gwas_dir / f"{key}.pval"
        if not path.exists():
            print(f"[snp-pvalues] {key}: no converted GWAS file, skipped", file=sys.stderr)
            continue
        gwas = pd.read_csv(path, sep="\t", dtype={"SNP": str})
        gwas = gwas[np.isin(pd.util.hash_array(gwas["SNP"].to_numpy(dtype=object)), mapped)].drop_duplicates("SNP")
        table = pa.table({"gwas_key": pa.array([key] * len(gwas)).dictionary_encode(),
                          "snp": pa.array(gwas["SNP"]), "p": pa.array(gwas["P"].astype(float))},
                         schema=schema)
        writer = writer or pq.ParquetWriter(out_path, schema, compression="zstd")
        writer.write_table(table)
        n += len(gwas)
        print(f"[snp-pvalues] {key}: {len(gwas)} SNPs", flush=True)
    if writer is not None:
        writer.close()
    return n > 0


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #

def main():
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    tissue_map = yaml.safe_load(args.tissue_map.read_text()) or {} if args.tissue_map else {}

    manifest = load_manifest(args.manifest, args.samplesheet, tissue_map)

    score_files = [f for d in args.scores_dir for f in d.glob("*.genes.out")]
    if not score_files:
        sys.exit("ERROR: no *.genes.out files found")
    runs, scores, coords = collect_scores(score_files, manifest)

    run_cols = ["id", "trait_id", "gwas", "gwas_key", "num_samples", "mapping_id", "mapping_label",
                "mapping_type", "tissue", "tissue_group", "pos_window", *MAPPING_PARAM_COLS]
    runs = runs.merge(manifest[run_cols].rename(columns={"id": "analysis_id"}), on="analysis_id")
    missing = set(manifest["id"]) - set(runs["analysis_id"])
    if missing:
        print(f"WARNING: {len(missing)} manifest analyses have no gene scores: {sorted(missing)}",
              file=sys.stderr)

    runs["sheet_row"] = read_order(args.order).reindex(runs["analysis_id"]).to_numpy()

    genes = build_genes(args.gene_annotation, coords, args.gene_types)

    annot_files = [f for f in args.annots_dir.glob("*.annot")
                   if f.name.removesuffix(".annot") in set(manifest["mapping_id"])]
    snp_path = args.outdir / "gene_snps.parquet" if args.snp_lists else None
    sources_of = read_merge_manifest(args.merge_manifest)
    mapping_genes, mapping_stats, mapping_overlap, mapped_snps = collect_mappings(
        annot_files, snp_path, sources_of, args.sources_dir if args.snp_lists else None, args.workers)
    mapping_meta = (manifest.drop_duplicates("mapping_id")
                    [["mapping_id", "mapping_label", "mapping_type", "tissue", "tissue_group",
                      "pos_window", *MAPPING_PARAM_COLS]])
    mapping_meta = mapping_meta.assign(
        hic_id=mapping_meta["mapping_id"].map(lambda m: sources_of.get(m, {}).get("hic_mapping_id")))
    mapping_stats = mapping_meta.merge(mapping_stats, on="mapping_id", how="right")
    # A mapping stands where its first samplesheet row stands (several GWAS can share it)
    mapping_stats["sheet_row"] = mapping_stats["mapping_id"].map(runs.groupby("mapping_id")["sheet_row"].min())

    outputs = {
        "runs.parquet": runs,
        "gene_scores.parquet": scores,
        "genes.parquet": genes,
        "mapping_stats.parquet": mapping_stats,
        "mapping_genes.parquet": mapping_genes,
        "mapping_overlap.parquet": mapping_overlap,
    }
    if args.gene_exons:
        outputs["exons.parquet"] = build_exons(args.gene_exons, genes)
    hic_regions = build_hic_regions(args.hic_regions_dir, genes)
    if hic_regions is not None:
        outputs["hic_regions.parquet"] = hic_regions
    for name, df in outputs.items():
        df.to_parquet(args.outdir / name, index=False, compression="zstd")

    extra = ["gene_snps.parquet"] if args.snp_lists else []
    if snp_path is not None and snp_path.exists() and args.gwas_dir:
        if write_snp_pvalues(mapped_snps, args.gwas_dir, manifest["gwas_key"].dropna(),
                             args.outdir / "snp_pvalues.parquet"):
            extra.append("snp_pvalues.parquet")
    if snp_path is not None and snp_path.exists() and args.bim:
        if write_snp_positions(mapped_snps, args.bim, args.outdir / "snp_positions.parquet"):
            extra.append("snp_positions.parquet")
    files = sorted(list(outputs) + extra)
    meta = {
        "schema_version": SCHEMA_VERSION,
        "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "pipeline_version": args.pipeline_version,
        "n_runs": int(len(runs)),
        "n_analyses": int(runs["analysis_id"].nunique()),
        "methods": sorted(runs["method"].unique().tolist()),
        "gwas": sorted(runs["gwas"].unique().tolist()),
        "n_mappings": int(len(mapping_stats)),
        "files": files,
    }
    (args.outdir / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"[done] {meta['n_runs']} runs, {len(scores)} gene scores, "
          f"{meta['n_mappings']} mappings -> {args.outdir}")


if __name__ == "__main__":
    main()
