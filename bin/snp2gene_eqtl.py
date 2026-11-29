#!/usr/bin/env python3
import pandas as pd
from pathlib import Path
import argparse
import logging
import pickle

from snp_matching import clean_chr, find_column, load_reference, match_to_reference

logger = logging.getLogger("snp2gene_eqtl")

# Header names (lower case) per field, used when no column index is given. GTEx lists
# several p values (pval_nominal, pval_beta, ...): with more than one the run stops
# and eqtl_pval_col has to name the intended one
HEADER_ALIASES = {
    "gene_id": (["gene_id", "phenotype_id"], "gene_id_col"),
    "variant_id": (["variant_id"], "var_id_col"),
    "pval": (["pval_nominal", "pval_beta", "pval", "p", "pvalue", "p_value"], "eqtl_pval_col"),
    "distance": (["tss_distance", "tss_dist", "distance"], "tss_dist_col"),
}


def resolve_column(columns, field, index, path):
    """0-based column of field: the given index, else the one header that names it"""
    aliases, param = HEADER_ALIASES[field]
    if index is not None:
        if not 0 <= index < len(columns):
            raise SystemExit(f"ERROR: {param} {index} is outside the {len(columns)} columns of {path}")
        logger.info(f"{field}: column {index} '{columns[index]}' ({param})")
        return index
    try:
        found = find_column([c.strip().lower() for c in columns], aliases, field)
    except SystemExit as e:
        raise SystemExit(f"{e} ({path}; set {param}, 0-based)")
    if found is None:
        raise SystemExit(f"ERROR: no {field} column found in the header of {path} "
                         f"({list(columns)}); set {param} (0-based column index).")
    logger.info(f"{field}: column {found} '{columns[found]}' found by header name")
    return found

def parse_args():
    parser = argparse.ArgumentParser(
        description="Create SNP-gene annotation fi  le for MAGMA from eQTL data and Ensembl annotation."
    )

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="Path to eQTL file of GTEx. Should have columns 'gene_id' and 'variant_id'."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="Path to output file (will be a .pkl file)."
    )

    parser.add_argument(
        "-p", "--pval",
        type=float,
        required=False,
        help="Filter threshold of 'qval' column to determine significant eQTLs."    
    )

    parser.add_argument(
        "-d", "--distance",
        type=int,
        required=False,
        help="Filter threshold of max distance to TSS in bp to determine relevant eQTLs."    
    )

    parser.add_argument(
        "-c_g", "--col_gene",
        type=int,
        required=False,
        help="0-based index of the gene id column; default: found by header name."
    )

    parser.add_argument(
        "-c_v", "--col_variant",
        type=int,
        required=False,
        help="0-based index of the variant id column; default: found by header name."
    )

    parser.add_argument(
        "-c_p", "--col_pval",
        type=int,
        required=False,
        help="0-based index of the p-value column; default: found by header name."
    )

    parser.add_argument(
        "-c_d", "--col_distance",
        type=int,
        required=False,
        help="0-based index of the TSS distance column; default: found by header name."
    )

    parser.add_argument(
        "--bim",
        type=str,
        required=False,
        help="Reference PLINK .bim. eQTL variants are matched to it on chromosome, position and "
             "allele pair and get its SNP ids; without it the ids are CHR:POS:REF:ALT from GTEx."
    )

    parser.add_argument(
        "--lookup",
        type=str,
        required=False,
        help="GTEx v8 variant lookup table (columns variant_id, ..., variant_id_b37). Needed for "
             "GTEx v8 (hg38) eQTLs: their variants are translated to hg19 (b37) first."
    )

    return parser.parse_args()


def translate_b38_to_b37(variant_ids, lookup_path):
    """GTEx v8 variant ids (chr1_123_A_G_b38) -> the b37 ids GTEx lists for them.

    Variants without a b37 position (not lifted over) come back as NaN
    """
    needed = set(variant_ids.unique())
    found = []
    for chunk in pd.read_csv(lookup_path, sep="\t", usecols=["variant_id", "variant_id_b37"],
                             dtype=str, chunksize=5_000_000):
        found.append(chunk[chunk["variant_id"].isin(needed)])
    table = pd.concat(found).drop_duplicates("variant_id").set_index("variant_id")["variant_id_b37"]
    table = table.where(table.notna() & (table != "."))
    b37 = variant_ids.map(table)
    logger.info(f"Lifted {int(table.notna().sum())} of {len(needed)} distinct b38 variants to b37 "
                f"via {lookup_path}")
    return b37


def ids_to_reference(variant_ids, bim_path):
    """GTEx b37 variant ids (1_123_A_G) -> the reference .bim's id for the same variant"""
    parts = variant_ids.str.split("_", expand=True)
    df = pd.DataFrame({
        "chr": clean_chr(parts[0]),
        "pos": pd.to_numeric(parts[1], errors="coerce"),
        "a1": parts[3].str.upper(),
        "a2": parts[2].str.upper(),
    })
    df["snpid"] = df["chr"] + ":" + df["pos"].astype("Int64").astype(str) + ":" + df["a2"] + ":" + df["a1"]
    df["variant_id"] = variant_ids.values
    df = df.dropna(subset=["pos", "a1", "a2"]).drop_duplicates("variant_id")
    df["pos"] = df["pos"].astype("int64")
    matched = match_to_reference(df, load_reference(bim_path), "eQTL variants")
    return matched.set_index("variant_id")["ref_id"]


def main():
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s")

    file_path_snp = Path(args.input)
    output_file = Path(args.output)

    gene_snps = pd.read_csv(file_path_snp, sep="\t", compression="infer")

    cols = [resolve_column(gene_snps.columns, "gene_id", args.col_gene, file_path_snp),
            resolve_column(gene_snps.columns, "variant_id", args.col_variant, file_path_snp)]

    if args.pval is not None:
        cols.append(resolve_column(gene_snps.columns, "pval", args.col_pval, file_path_snp))
    if args.distance is not None:
        cols.append(resolve_column(gene_snps.columns, "distance", args.col_distance, file_path_snp))
    if len(set(cols)) < len(cols):
        raise SystemExit(f"ERROR: one column of {file_path_snp} is used for two fields: {cols}")

    gene_snps = gene_snps.iloc[:, cols]

    names = ["gene_id", "variant_id"]
    if args.pval is not None:
        names.append("pval")
    if args.distance is not None:
        names.append("distance")

    gene_snps.columns = names

    n_input = len(gene_snps)
    if args.pval is not None:
        gene_snps = gene_snps[pd.to_numeric(gene_snps["pval"], errors="coerce") <= args.pval]
    if args.distance is not None:
        # GTEx tss_distance is signed (upstream < 0)
        gene_snps = gene_snps[pd.to_numeric(gene_snps["distance"], errors="coerce").abs() <= args.distance]
    if gene_snps.empty:
        raise SystemExit(f"ERROR: no eQTL pairs left after filtering {file_path_snp} "
                         f"({n_input} pairs read; eqtl_pval_thresh={args.pval}, "
                         f"eqtl_tss_thresh={args.distance}). Relax the thresholds or check the columns.")

    # Clean IDs
    gene_snps["gene_id"] = gene_snps["gene_id"].str.replace(r"\..*$", "", regex=True)
    n_pairs = len(gene_snps)

    if gene_snps["variant_id"].str.endswith("_b38").any():
        if not args.lookup:
            raise SystemExit("ERROR: the eQTL file has GTEx v8 (b38) variant ids but no --lookup table "
                             "was given to translate them to hg19; set params.gtex_lookup_table.")
        gene_snps["variant_id"] = translate_b38_to_b37(gene_snps["variant_id"], args.lookup)
        gene_snps = gene_snps.dropna(subset=["variant_id"])
        if gene_snps.empty:
            raise SystemExit(f"ERROR: none of the {n_pairs} filtered eQTL pairs of {file_path_snp} "
                             f"could be lifted to hg19 with {args.lookup}.")
    gene_snps["variant_id"] = gene_snps["variant_id"].str.replace(r"_b37$", "", regex=True)

    if args.bim:
        ref_ids = ids_to_reference(gene_snps["variant_id"], args.bim)
        gene_snps["variant_id"] = gene_snps["variant_id"].map(ref_ids)
        gene_snps = gene_snps.dropna(subset=["variant_id"])
    else:
        gene_snps["variant_id"] = gene_snps["variant_id"].str.replace("_", ":")
    if gene_snps.empty:
        raise SystemExit(f"ERROR: none of the {n_pairs} filtered eQTL pairs of {file_path_snp} "
                         f"matched a reference variant (check genome build / --lookup / --bim).")
    logger.info(f"Kept {len(gene_snps)} of {n_pairs} significant eQTL pairs "
                f"({gene_snps['gene_id'].nunique()} genes)")

    # Group by gene
    gene_to_snps = (
        gene_snps
        .groupby("gene_id", sort=False)["variant_id"]
        .apply(set)
        .to_dict()
    )

    # Save as pickle
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "wb") as f:
        pickle.dump(gene_to_snps, f, protocol=pickle.HIGHEST_PROTOCOL)

    print(f"[INFO] Saved eQTL mapping to {output_file}")

if __name__ == "__main__":
    main()
