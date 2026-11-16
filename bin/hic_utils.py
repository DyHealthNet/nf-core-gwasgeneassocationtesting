#!/usr/bin/env python3

#from __future__ import annotations
import pickle
import sys
from pathlib import Path
import pandas as pd
import numpy as np
import re
from intervaltree import Interval, IntervalTree
from collections import defaultdict
import cooler

from snp_matching import PLINK_CHROM


def ensure_chr(x: str) -> str:
    """'1' / 'chr1' -> 'chr1'; X, Y, XY, M/MT as their PLINK code ('chrX' -> 'chr23'), so GTF,
    Hi-C and BIM chromosomes compare equal"""
    c = str(x).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return "chr" + PLINK_CHROM.get(c.upper(), c)

def get_col_with_index(colname, mapping, df, default="."):
    # Extract columns using mapping, fill missing with default
    idx = mapping.get(colname, None)
    if idx is not None and idx < df.shape[1]:
        return df.iloc[:, idx]
    else:
        return pd.Series([default]*len(df))
        
def read_SNP_bim(bim_path: Path) -> pd.DataFrame:
    """Read a PLINK BIM into Chromosome / Start / snp_id, keeping the BIM's SNP ids
    """
    df = pd.read_csv(
        bim_path,
        sep=r"\s+",
        header=None,
        usecols=[0, 1, 3, 4, 5],
        names=["Chromosome", "orig_snp_id", "Position", "A1", "A2"],
        dtype={
            "Chromosome": str,
            "orig_snp_id": str,
            "Position": "int32",
            "A1": str,
            "A2": str,
        }
    )

    df["Chromosome"] = df["Chromosome"].map(ensure_chr)

    # 1-based; Hi-C anchors are 0-based half-open
    df["Start"] = df["Position"]

    # BIM's own id; ids rebuilt from A1/A2 would not match (A1/A2 is not REF/ALT)
    df["snp_id"] = df["orig_snp_id"]

    return df[["Chromosome", "Start", "snp_id"]]


def filter_interaction_distance(df: pd.DataFrame, max_distance: int) -> pd.DataFrame:
    """Keep cis contacts whose span (outer edge to outer edge) is <= max_distance; drop trans contacts"""
    span = (np.maximum(df["end1"], df["end2"]) - np.minimum(df["start1"], df["start2"]))
    keep = (df["chrom1"] == df["chrom2"]) & (span <= max_distance)
    n_trans = int((df["chrom1"] != df["chrom2"]).sum())
    if n_trans:
        print(f"[hic] max_interaction_distance set: dropped {n_trans} interchromosomal contacts", file=sys.stderr)
    return df[keep]


def hic_file_format(path) -> str:
    """'bedpe' (also .bedpe.gz), 'cool' or 'mcool'; anything else stops"""
    name = str(path).lower()
    name = name[:-3] if name.endswith(".gz") else name
    fmt = name.rsplit(".", 1)[-1]
    if fmt not in ("bedpe", "cool", "mcool") or (fmt != "bedpe" and str(path).lower().endswith(".gz")):
        raise ValueError(f"Unsupported Hi-C file {path}: use .bedpe, .bedpe.gz, .cool or .mcool")
    return fmt


def read_hic(
    hic_path: Path,
    resolution: int | None,
    bedpe_column_indexes: dict | None,
    max_interaction_distance: int | None,
    min_hic_score: float | None,
    ) -> pd.DataFrame:

    hic_format = hic_file_format(hic_path)

    if hic_format == "bedpe":
        return read_hic_bedpe(
            bedpe_path=hic_path,
            col_index_mapping=bedpe_column_indexes,
            max_interaction_distance=max_interaction_distance,
            min_hic_score=min_hic_score,
        )
    elif hic_format == "cool" or hic_format == "mcool":
        return read_hic_cool(
                cool_path=hic_path,
                resolution=resolution,
                max_interaction_distance=max_interaction_distance,
                min_hic_score=min_hic_score,
            )
    else:
        raise ValueError(f"Unsupported Hi-C format: {hic_format}")

def read_hic_cool(
    cool_path: Path | str,
    resolution: int | None = None,
    max_interaction_distance: int | None = None,
    min_hic_score: float | None = None,
) -> pd.DataFrame:
    """
    Read a .cool or .mcool Hi-C file and return a pandas df object.
    
    Arguments
    ---------
    cool_path : Path or str
        Path to a .cool or .mcool file.
        For multi-resolution .mcool files, resolution must be specified.
    resolution : int, optional
        Resolution (bin size) to select from a multi-resolution .mcool.
        Ignored for single-resolution .cool files.
    max_interaction_distance : int, optional
        Maximum allowed genomic distance between interacting bins.
    min_hic_score : float, optional
        Minimum contact count / score to keep
    """

    cool_path = str(cool_path)

    # Handle multi-resolution .mcool
    if cool_path.endswith(".mcool"):
        if resolution is None:
            raise ValueError("For multi-resolution .mcool, you must specify a resolution (e.g. 5000).")
        clr = cooler.Cooler(f"{cool_path}::/resolutions/{resolution}")
    else:
        clr = cooler.Cooler(cool_path)

    # Load bins and pixels
    bins = clr.bins()[:]
    pixels = clr.pixels()[:]

    # Merge to get genomic coordinates
    df = pixels.merge(
        bins, left_on="bin1_id", right_index=True
    ).merge(
        bins, left_on="bin2_id", right_index=True,
        suffixes=("1", "2")
    )

    # Convert to BEDPE-like dataframe
    df = pd.DataFrame({
        "chrom1": df["chrom1"].map(ensure_chr),
        "start1": df["start1"].astype(int),
        "end1": df["end1"].astype(int),
        "chrom2": df["chrom2"].map(ensure_chr),
        "start2": df["start2"].astype(int),
        "end2": df["end2"].astype(int),
        "score": df["count"].astype(float)
    })

    # Filter by interaction distance
    if max_interaction_distance is not None:
        df = filter_interaction_distance(df, max_interaction_distance)

    # Filter by minimum Hi-C score
    if min_hic_score is not None:
        df = df[df["score"] >= min_hic_score]

    return df

def build_promoter_trees(promoter_df):
    """
    For each chromosome, build an IntervalTree of promoter regions.
    Returns a dictionary mapping chromosome names to IntervalTrees
    """
    trees = defaultdict(IntervalTree)
    promoter_df = promoter_df.copy()
    promoter_df["Start"] = promoter_df["Start"].astype(int)
    promoter_df["End"]   = promoter_df["End"].astype(int)

    for row in promoter_df.itertuples(index=False):
        trees[row.Chromosome].add(
            Interval(row.Start, row.End, row.gene_id)
        )
    return dict(trees)

def build_snp_points(snp_df):
    """
    Build SNP point indices per chromosome.
    Returns:
      dict[chrom] = (positions_array, snp_id_array)
    """
    snp_points = {}

    for chrom, sub in snp_df.groupby("Chromosome", sort=False):
        positions = sub["Start"].to_numpy(dtype=np.int64)
        snp_ids   = sub["snp_id"].to_numpy()

        order = np.argsort(positions)
        snp_points[chrom] = (
            positions[order],
            snp_ids[order]
        )

    return snp_points

def map_hic_to_genes_and_snps(
    hic_df,
    promoter_trees,
    snp_points
):
    """
    This functions finds where Hi-C interactions overlap promoters and SNPs.
    Returns a DataFrame with columns: gene_id, snp_id
    1) For each Hi-C interaction, define both anchor orientations.
    2) For each anchor orientation:
        a) Find overlapping promoters using IntervalTree.
        b) Find overlapping SNPs using binary search on SNP positions.
    3) Record all gene_id and snp_id pairs
    """
    results = []

    for row in hic_df.itertuples(index=False):
        # define both anchor orientations
        anchors = [
            # promoter_anchor, snp_anchor
            (row.chrom1, row.start1, row.end1,
             row.chrom2, row.start2, row.end2),
            # reversed orientation
            (row.chrom2, row.start2, row.end2,
             row.chrom1, row.start1, row.end1),
        ]

        for p_chr, p_start, p_end, s_chr, s_start, s_end in anchors:
            # ---- promoter overlap ----
            # Fetch promotor regions for chromosome
            prom_tree = promoter_trees.get(p_chr)
            if not prom_tree:
                continue
            # find overleps between Hi-C promoter anchor and promoters
            promoter_hits = prom_tree.overlap(p_start, p_end)
            if not promoter_hits:
                continue

            # ---- SNP point overlap ----
            # Fetch SNP positions for chromosome
            snp_data = snp_points.get(s_chr)
            if not snp_data:
                continue
            positions, snp_ids = snp_data
            # SNPs in the anchor: BEDPE/cool [start, end) is 0-based half-open, the BIM
            # position 1-based, so start < pos <= end
            left  = np.searchsorted(positions, s_start, side="right")
            right = np.searchsorted(positions, s_end,   side="right")
            if left == right:
                continue
            hit_snps = snp_ids[left:right]

            # ---- record ----
            for prom in promoter_hits:
                gene_id = prom.data
                for snp_id in hit_snps:
                    results.append((gene_id, snp_id))

    return (
        pd.DataFrame(results, columns=["gene_id", "snp_id"])
        .drop_duplicates()
        .reset_index(drop=True)
    )


def map_hic_to_gene_regions(hic_df, promoter_trees):
    """
    The far anchors of the Hi-C interactions that touch a gene's anchor region.
    Returns a DataFrame with columns: gene_id, chrom, start, end
    """
    results = []
    for row in hic_df.itertuples(index=False):
        anchors = [
            (row.chrom1, row.start1, row.end1, row.chrom2, row.start2, row.end2),
            (row.chrom2, row.start2, row.end2, row.chrom1, row.start1, row.end1),
        ]
        for p_chr, p_start, p_end, s_chr, s_start, s_end in anchors:
            prom_tree = promoter_trees.get(p_chr)
            if not prom_tree:
                continue
            for prom in prom_tree.overlap(p_start, p_end):
                results.append((prom.data, s_chr, s_start, s_end))
    return pd.DataFrame(results, columns=["gene_id", "chrom", "start", "end"])


def merge_gene_regions(regions: pd.DataFrame) -> pd.DataFrame:
    """Unversioned gene ids, overlapping or touching regions of a gene merged into one"""
    if regions.empty:
        return pd.DataFrame(columns=["gene_id", "chrom", "start", "end"])
    df = regions.assign(gene_id=regions["gene_id"].astype(str).str.split(".", n=1).str[0],
                        chrom=regions["chrom"].astype(str).str.replace("^chr", "", regex=True))
    df = df.sort_values(["gene_id", "chrom", "start"])
    out = []
    for (gene, chrom), sub in df.groupby(["gene_id", "chrom"], sort=False):
        cur_s = cur_e = None
        for s, e in zip(sub["start"].astype(int), sub["end"].astype(int)):
            if cur_e is not None and s <= cur_e:
                cur_e = max(cur_e, e)
                continue
            if cur_e is not None:
                out.append((gene, chrom, cur_s, cur_e))
            cur_s, cur_e = s, e
        out.append((gene, chrom, cur_s, cur_e))
    return pd.DataFrame(out, columns=["gene_id", "chrom", "start", "end"])


def read_hic_bedpe(
    bedpe_path: Path,
    col_index_mapping,
    max_interaction_distance=None,
    min_hic_score=None,
):
    df = pd.read_csv(bedpe_path, sep=r"\s+", header=None)
    # If first row contains header text, drop it
    try:
        int(df.iloc[0, int(col_index_mapping.get("start1", 1))])
    except (ValueError, TypeError, IndexError):
        df = df.iloc[1:].reset_index(drop=True)

    df = pd.DataFrame({
        "chrom1": get_col_with_index("chrom1", col_index_mapping, df).map(ensure_chr),
        "start1": get_col_with_index("start1", col_index_mapping, df).astype(int),
        "end1": get_col_with_index("end1", col_index_mapping, df).astype(int),
        "chrom2": get_col_with_index("chrom2", col_index_mapping, df).map(ensure_chr),
        "start2": get_col_with_index("start2", col_index_mapping, df).astype(int),
        "end2": get_col_with_index("end2", col_index_mapping, df).astype(int),
        "score": get_col_with_index("score", col_index_mapping, df, default=np.nan)
    })

    if max_interaction_distance is not None:
        df = filter_interaction_distance(df, max_interaction_distance)

    if min_hic_score is not None:
        df = df[df["score"] >= min_hic_score]

    return df


def _parse_attribute(attr_field: str, key: str) -> str | None:
    """Extract a value for `key` from a GTF attribute field.

    Example: attr_field = 'gene_id "ENSG000001"; gene_name "TP53";'
    _parse_attribute(attr_field, 'gene_id') -> 'ENSG000001'
    """
    if not isinstance(attr_field, str):
        return None
    m = re.search(fr'{re.escape(key)} "([^"]+)"', attr_field)
    return m.group(1) if m else None


def read_coding_gtf(gtf_path: Path, include_pseudogenes: bool = False) -> pd.DataFrame:
    """
    Parse a GTF and keep the rows of genes with an allowed biotype.

    Biotypes:
        - protein_coding (always included)
        - pseudogene (optional)
    """

    gtf_cols = [
        "chr", "source", "feature", "start", "end",
        "score", "strand", "frame", "attributes"
    ]
    gtf = pd.read_csv(
        gtf_path,
        sep="\t",
        comment="#",
        names=gtf_cols,
        dtype=str,
        low_memory=False,
    )

    # Fetch gene_id and gene_type/gene_biotype from gtf
    gtf["gene_id"] = gtf["attributes"].apply(
        lambda a: _parse_attribute(a, "gene_id")
    )
    gtf["gene_type"] = gtf["attributes"].apply(
        lambda a: _parse_attribute(a, "gene_type")
        or _parse_attribute(a, "gene_biotype")
    )

    # Select allowed gene biotypes
    allowed_biotypes = {"protein_coding"}
    if include_pseudogenes:
        allowed_biotypes.add("pseudogene")

    genes = gtf[
        (gtf["feature"] == "gene") &
        (gtf["gene_type"].isin(allowed_biotypes))
    ]

    if genes.empty:
        raise ValueError("No genes found with requested biotypes")

    return gtf[gtf["gene_id"].isin(set(genes["gene_id"]))]


def gtf_to_promoters(
    gtf_path: Path,
    promoter_upstream: int = 2000,
    promoter_downstream: int = 0,
    include_pseudogenes: bool = False,
    gtf: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """
    Parse a GTF and return transcript-level promoters.

    Output columns:
        ["Chromosome", "Start", "End", "gene_id"]

    Coordinates:
        Start = 0-based
        End   = 1-based inclusive (BED compatible)

    `gtf`: an already parsed read_coding_gtf() result
    """
    if gtf is None:
        gtf = read_coding_gtf(gtf_path, include_pseudogenes)

    # Select transcripts belonging to those genes
    transcripts = gtf[gtf["feature"] == "transcript"].copy()

    if transcripts.empty:
        raise ValueError("No transcript features found after filtering")

    transcripts["start_i"] = transcripts["start"].astype(int)
    transcripts["end_i"] = transcripts["end"].astype(int)

    # Compute promoter coordinates
    def promoter_coords(row):
        if row["strand"] == "+":
            # if the strand is + get the region promoter_upstream of the start site and promoter_downstream of the start site
            tss = row["start_i"]
            p_start = max(1, tss - promoter_upstream)
            p_end = tss + promoter_downstream
        else:
            # if the strand is - get the region promoter_upstream of the end site and promoter_downstream of the end site
            tss = row["end_i"]
            p_start = max(1, tss - promoter_downstream)
            p_end = tss + promoter_upstream

        return p_start - 1, p_end

    transcripts[["Start", "End"]] = transcripts.apply(
        promoter_coords, axis=1, result_type="expand"
    )

    # Final promoters DataFrame
    promoters_df = (
        transcripts[["chr", "Start", "End", "gene_id"]]
        .rename(columns={"chr": "Chromosome"})
        .drop_duplicates()
        .reset_index(drop=True)
    )

    promoters_df["Chromosome"] = promoters_df["Chromosome"].map(ensure_chr)

    """# Remove MHC region 
    def remove_mhc(df):
        return df[
            ~(
                (df["Chromosome"] == "chr6") &
                (df["End"] > 28477797) &
                (df["Start"] < 33448354)
            )
        ].copy()
    promoters_df = remove_mhc(promoters_df)"""

    return promoters_df


def gtf_to_exons(
    gtf_path: Path,
    include_pseudogenes: bool = False,
    gtf: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """
    Parse a GTF and return the exons of the same genes gtf_to_promoters uses.

    H-MAGMA links a SNP to a gene when the other Hi-C anchor overlaps the
    gene's promoter or one of its exons (Sey et al. 2020, Methods).

    Output columns and coordinates as in gtf_to_promoters
    """
    if gtf is None:
        gtf = read_coding_gtf(gtf_path, include_pseudogenes)

    exons = gtf[gtf["feature"] == "exon"]
    if exons.empty:
        raise ValueError("No exon features found after filtering")

    exons_df = pd.DataFrame({
        "Chromosome": exons["chr"].map(ensure_chr),
        "Start": exons["start"].astype(int) - 1,
        "End": exons["end"].astype(int),
        "gene_id": exons["gene_id"],
    })
    return exons_df.drop_duplicates().reset_index(drop=True)


HIC_ANCHORS = ("promoter", "exon", "both")


def gtf_to_anchors(
    gtf_path: Path,
    anchor: str = "promoter",
    promoter_upstream: int = 2000,
    promoter_downstream: int = 0,
    include_pseudogenes: bool = False,
) -> pd.DataFrame:
    """Gene regions a Hi-C anchor must overlap: promoters, exons, or both"""
    if anchor not in HIC_ANCHORS:
        raise ValueError(f"anchor must be one of {HIC_ANCHORS}, got '{anchor}'")
    gtf = read_coding_gtf(gtf_path, include_pseudogenes)
    parts = []
    if anchor in ("promoter", "both"):
        parts.append(gtf_to_promoters(gtf_path, promoter_upstream, promoter_downstream, gtf=gtf))
    if anchor in ("exon", "both"):
        parts.append(gtf_to_exons(gtf_path, gtf=gtf))
    return pd.concat(parts, ignore_index=True).drop_duplicates().reset_index(drop=True)



def from_coding_genes_txt_get_genes_and_promoters(coding_genes_path: Path, coding_genes_column_indexes: dict, 
                                promoter_upstream: int = 2000,
                                 promoter_downstream: int = 0) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read a text file with coding gene ids (one per line) and return promoters and genes DataFrames.

    - promoters_df: columns ["Chromosome", "Start", "End", "gene_id"] (transcript-level promoters)
    - genes_df: columns ["chr", "start", "end", "gene_id"]

    Coordinates: Start is 0-based (converted from GTF 1-based), End is kept as GTF end (1-based inclusive), matching BED/PyRanges conventions
    """
    # Read whitespace-separated Ensembl coding genes file. Expected columns (example):
    # gene_id  chrom  start  end  strand  gene_name
    df = pd.read_csv(coding_genes_path, sep=r'\s+', header=None, comment='#', dtype=str, engine='python')

    df = pd.DataFrame({
        "gene_id": get_col_with_index("gene_id", coding_genes_column_indexes, df).astype(str),
        "Chromosome": get_col_with_index("chromosome", coding_genes_column_indexes, df).astype(str).map(ensure_chr),
        "start": get_col_with_index("start", coding_genes_column_indexes, df).astype(int),
        "end": get_col_with_index("end", coding_genes_column_indexes, df).astype(int),
        "strand": get_col_with_index("strand", coding_genes_column_indexes, df).astype(str)
    })

    # Build genes_df with requested columns: ['chr', 'start', 'end', 'gene_id']
    genes_df = pd.DataFrame({
        'Chromosome': df['Chromosome'],
        'Start': df['start'].astype(int) - 1,
        'End': df['end'].astype(int),
        'gene_id': df['gene_id'].astype(str)
    })
    genes_df = genes_df[['Chromosome', 'Start', 'End', 'gene_id']].drop_duplicates().reset_index(drop=True)


    # Compute transcript-/gene-level promoters from gene TSS (strand-aware)
    def _prom_coords(row):
        strand = row['strand']
        tss = row['start'] if strand == '+' else row['end']
        if strand == '+':
            p_start = max(1, tss - promoter_upstream)
            p_end = tss + promoter_downstream
        else:
            p_start = max(1, tss - promoter_downstream)
            p_end = tss + promoter_upstream
        return int(p_start) - 1, int(p_end)

    prom_coords = df.apply(lambda r: _prom_coords(r), axis=1, result_type='expand')
    df[['p_start0', 'p_end1']] = prom_coords

    promoters_df = pd.DataFrame({
        'Chromosome': df['Chromosome'],
        'Start': df['p_start0'].astype(int),
        'End': df['p_end1'].astype(int),
        'gene_id': df['gene_id'].astype(str)
    })
    promoters_df = promoters_df[['Chromosome', 'Start', 'End', 'gene_id']].drop_duplicates().reset_index(drop=True)

    return promoters_df, genes_df


def generate_annotation(snp_data: pd.DataFrame, output_path: Path) -> dict[str, set[str]]:
    """
    Create a dict mapping:
        gene_id -> set of snp_ids

    - Gene ID versions (e.g. ENSG00000123456.12) are stripped
    - Result is saved as a pickle (.pkl)
    """

    # Empty input → write empty dict
    if snp_data.empty:
        result = {}
        with open(output_path, "wb") as fh:
            pickle.dump(result, fh)
        return result

    # Keep only required columns
    df = snp_data[["gene_id", "snp_id"]].copy()

    # Keep panel SNP ids verbatim, they must match the GWAS and LD panel
    df["snp_id"] = df["snp_id"].astype(str)

    # Drop missing values
    df = df.dropna(subset=["gene_id", "snp_id"])

    # Strip Ensembl version suffix
    df["gene_id"] = (
        df["gene_id"]
        .astype(str)
        .str.split(".", n=1)
        .str[0]
    )

    # Build gene → SNP mapping
    gene_to_snps: dict[str, set[str]] = (
        df.groupby("gene_id")["snp_id"]
        .apply(lambda x: set(x))
        .to_dict()
    )
    
    print(df.head())

    # Save as pickle
    with open(output_path, "wb") as fh:
        pickle.dump(gene_to_snps, fh)

    #return gene_to_snps