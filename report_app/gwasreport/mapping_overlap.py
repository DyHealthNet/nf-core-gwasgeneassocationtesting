"""SNP overlap outside each mapped gene's body."""

import numpy as np
import pandas as pd
import pyarrow.dataset as ds


def mapping_pair_jaccard(path, genes, mapping_ids, *, exclude_body=False, pairs=True):
    """Return Jaccard indices for gene-SNP pairs or SNPs, and the excluded unknown-coordinate pair count.

    A SNP is retained for a mapping if at least one of its mapped genes is on another chromosome or has a
    gene body that does not contain it. Pairs with unknown gene or SNP coordinates are excluded.
    """
    coords = genes.drop_duplicates("gene").set_index("gene")[["chr", "start", "end"]]
    coords = coords.copy()
    coords["chr"] = coords["chr"].astype("string").str.replace(r"^chr", "", regex=True).str.upper()
    arrays = {mid: np.empty(0, dtype=np.uint64) for mid in mapping_ids}
    unknown = 0
    dataset = ds.dataset(path, format="parquet")
    scanner = dataset.scanner(columns=["mapping_id", "gene", "snp"],
                              filter=ds.field("mapping_id").isin(list(mapping_ids)), batch_size=250_000)
    for batch in scanner.to_batches():
        rows = batch.to_pandas()
        if not exclude_body:
            for mid, group in rows.groupby("mapping_id", observed=True):
                values = (pd.util.hash_pandas_object(group[["gene", "snp"]], index=False).to_numpy()
                          if pairs else pd.util.hash_array(group["snp"].astype(str).to_numpy()))
                arrays[mid] = np.union1d(arrays[mid], values)
            continue
        loc = coords.reindex(rows["gene"])
        parts = rows["snp"].astype("string").str.split(":", n=2, expand=True)
        if parts.shape[1] < 2:
            unknown += len(rows)
            continue
        chrom = parts[0].str.replace(r"^chr", "", regex=True).str.upper()
        pos = pd.to_numeric(parts[1], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
        gene_chr = loc["chr"].reset_index(drop=True)
        start = pd.to_numeric(loc["start"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
        end = pd.to_numeric(loc["end"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
        valid = (chrom.notna().to_numpy() & gene_chr.notna().to_numpy() & np.isfinite(pos)
                 & np.isfinite(start) & np.isfinite(end))
        unknown += int((~valid).sum())
        same_chr = chrom.eq(gene_chr).fillna(False).to_numpy()
        outside = valid & ~(same_chr & (pos >= start) & (pos <= end))
        for mid, group in rows.loc[outside].groupby("mapping_id", observed=True):
            hashes = (pd.util.hash_pandas_object(group[["gene", "snp"]], index=False).to_numpy()
                      if pairs else pd.util.hash_array(group["snp"].astype(str).to_numpy()))
            arrays[mid] = np.union1d(arrays[mid], hashes)
    matrix = np.full((len(mapping_ids), len(mapping_ids)), np.nan)
    for i, a in enumerate(mapping_ids):
        for j in range(i, len(mapping_ids)):
            b = mapping_ids[j]
            inter = np.intersect1d(arrays[a], arrays[b], assume_unique=True).size
            union = len(arrays[a]) + len(arrays[b]) - inter
            if union:
                matrix[i, j] = matrix[j, i] = inter / union
    return pd.DataFrame(matrix, index=mapping_ids, columns=mapping_ids), unknown
