#!/usr/bin/env python3
"""
H-MAGMA annotation generation (Python 3.11 translation of the R script)

Creates transcript-level SNP-to-gene annotations using:
- Gencode v26 exon/promoter/gene BED files
- EUR.bim (SNP list)
- Hi-C bedpe file (e.g., adult brain)

Outputs:
- pickle files for intermediate objects
- `Adultbrain.transcript.annot` final annotation file (tab-separated: gene_id, index, rsid1, rsid2, ...)

Note: This script uses `pandas` and `pyranges` for interval arithmetic
"""

#from __future__ import annotations
import argparse
from pathlib import Path
from hic_utils import (from_coding_genes_txt_get_genes_and_promoters, read_SNP_bim, gtf_to_anchors, generate_annotation, read_hic,
                        map_hic_to_genes_and_snps, map_hic_to_gene_regions, merge_gene_regions,
                        build_snp_points, build_promoter_trees, HIC_ANCHORS)


def main(coding_genes_path: str = None, 
     coding_genes_column_indexes: dict = None, 
     promoter_upstream: int = 2000, 
     promoter_downstream: int = 0, 
     bim_path: str = None, 
     hic_path: str = None, 
     hic_column_indexes: dict = None, 
     hic_resolution: int = None, 
     output_path: str = None, 
     max_interaction_distance: int = None, 
     min_hic_score: int = None,
     anchor: str = "promoter",
     regions_output: str = None):
    
    print("Starting H-MAGMA annotation generation...", flush=True)
    
    # 1) Read anchor regions (promoters, exons or both)
    if str(coding_genes_path).endswith((".gtf", ".gtf.gz")):
        promoter_df = gtf_to_anchors(coding_genes_path, anchor, promoter_upstream, promoter_downstream, include_pseudogenes=False)
    else:
        if anchor != "promoter":
            raise ValueError("Exon anchors need a GTF (--coding-genes-path *.gtf); a coding genes TXT has no exons")
        promoter_df, _genes = from_coding_genes_txt_get_genes_and_promoters(coding_genes_path,
                                                                            coding_genes_column_indexes,
                                                                            promoter_upstream,
                                                                            promoter_downstream)
    print(f"Read {len(promoter_df)} {anchor} anchor regions", flush=True)
    promoter_trees = build_promoter_trees(promoter_df)
    print("Built promoter interval trees", flush=True)
    
    # 2) Read Hi-C
    hic_df = read_hic(Path(hic_path), resolution=hic_resolution, bedpe_column_indexes=hic_column_indexes,
                      max_interaction_distance=max_interaction_distance, min_hic_score=min_hic_score)
    print(f"Read {len(hic_df)} Hi-C interactions", flush=True)
    print(hic_df.head(), flush=True)

    # Regions each gene is linked to
    if regions_output:
        regions = merge_gene_regions(map_hic_to_gene_regions(hic_df, promoter_trees))
        regions.to_csv(regions_output, sep="\t", index=False)
        print(f"Wrote {len(regions)} linked regions", flush=True)
    if not output_path:
        return

    # 3) Read SNPs
    snp_df = read_SNP_bim(bim_path)
    print(f"Read {len(snp_df)} SNPs from BIM file", flush=True)
    snp_points = build_snp_points(snp_df)
    print("Built SNP points", flush=True)

    snp_gene_df = map_hic_to_genes_and_snps(
        hic_df,
        promoter_trees,
        snp_points

    )
    print(f"Mapped to {len(snp_gene_df)} SNP-gene pairs", flush=True)
    
    # 4) Generate annotation
    generate_annotation(snp_gene_df, output_path)
    print("HIC-Mapping Done", flush=True)
    
def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate H-MAGMA SNP–gene annotations using Hi-C data"
    )
    
    # ------------------------
    # Gene annotation inputs
    # ------------------------
    parser.add_argument(
        "--coding-genes-path",
        type=Path,
        default=None,
        help="Path to GENCODE GTF or coding genes TXT file"
    )

    parser.add_argument(
        "--coding-genes-gene-id-col",
        type=int,
        default=None,
        help="Column index for gene_id in coding genes TXT"
    )
    parser.add_argument(
        "--coding-genes-chrom-col",
        type=int,
        default=None,
        help="Column index for chromosome in coding genes TXT"
    )
    parser.add_argument(
        "--coding-genes-start-col",
        type=int,
        default=None,
        help="Column index for gene start in coding genes TXT"
    )
    parser.add_argument(
        "--coding-genes-end-col",
        type=int,
        default=None,
        help="Column index for gene end in coding genes TXT"
    )
    parser.add_argument(
        "--coding-genes-strand-col",
        type=int,
        default=None,
        help="Column index for strand in coding genes TXT"
    )
    parser.add_argument(
        "--promoter-upstream",
        type=int,
        default=2000,
        help="Bases upstream of TSS to define promoter"
    )
    parser.add_argument(
        "--promoter-downstream",
        type=int,
        default=0,
        help="Bases downstream of TSS to define promoter"
    )
    parser.add_argument(
        "--anchor",
        choices=HIC_ANCHORS,
        default="promoter",
        help="Gene regions the Hi-C anchor must overlap: promoter, exon or both (H-MAGMA uses both)"
    )

    # ------------------------
    # SNP (BIM) inputs
    # ------------------------
    parser.add_argument(
        "--bim-path",
        type=Path,
        default=None,
        help="Path to PLINK BIM file"
    )

    # ------------------------
    # Hi-C inputs
    # ------------------------

    parser.add_argument(
        "--hic-resolution",
        type=int,
        default=None,
        help="Resolution for .mcool files (bp)"
    )
    parser.add_argument(
        "--hic-path",
        type=Path,
        default=None,
        help="Path to Hi-C BEDPE file"
    )
    parser.add_argument("--hic-chrom1-col", type=int, default=0)
    parser.add_argument("--hic-start1-col", type=int, default=1)
    parser.add_argument("--hic-end1-col", type=int, default=2)
    parser.add_argument("--hic-chrom2-col", type=int, default=3)
    parser.add_argument("--hic-start2-col", type=int, default=4)
    parser.add_argument("--hic-end2-col", type=int, default=5)
    parser.add_argument("--hic-score-col", type=int, default=None)

    parser.add_argument(
        "--max-interaction-distance",
        type=int,
        default=None,
        help="Maximum genomic distance for Hi-C interactions (bp)"
    )

    parser.add_argument(
        "--min-hic-score",
        type=float,
        default=None,
        help="Minimum Hi-C interaction score"
    )

    # ------------------------
    # Output
    # ------------------------
    parser.add_argument(
        "--output-path",
        type=Path,
        default=None,
        help="Output PKL file"
    )
    parser.add_argument(
        "--regions-output",
        type=Path,
        default=None,
        help="Also write the Hi-C regions each gene is linked to (TSV: gene_id, chrom, start, end); "
             "without --output-path only these are computed"
    )

    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()

    coding_genes_column_indexes = None
    if args.coding_genes_gene_id_col is not None:
        coding_genes_column_indexes = {
            "gene_id": args.coding_genes_gene_id_col,
            "chromosome": args.coding_genes_chrom_col,
            "start": args.coding_genes_start_col,
            "end": args.coding_genes_end_col,
            "strand": args.coding_genes_strand_col,
        }

    hic_column_indexes = None
    hic_column_indexes = {
        "chrom1": args.hic_chrom1_col,
        "start1": args.hic_start1_col,
        "end1": args.hic_end1_col,
        "chrom2": args.hic_chrom2_col,
        "start2": args.hic_start2_col,
        "end2": args.hic_end2_col,
    }

    if args.hic_score_col is not None and args.hic_score_col != "None":
        hic_column_indexes["score"] = args.hic_score_col

    print("Parsed arguments in python script:")
    print(args.coding_genes_path)
    print(args.promoter_upstream)
    print(args.promoter_downstream)
    print(args.bim_path)
    print(args.output_path)
    print(args.max_interaction_distance)
    print(args.min_hic_score)
    print(args.hic_resolution)

    main(
        coding_genes_path=args.coding_genes_path,
        coding_genes_column_indexes=coding_genes_column_indexes,
        promoter_upstream=args.promoter_upstream,
        promoter_downstream=args.promoter_downstream,
        bim_path=args.bim_path,
        hic_path=args.hic_path,
        hic_column_indexes=hic_column_indexes,
        output_path=args.output_path,
        max_interaction_distance=args.max_interaction_distance,
        min_hic_score=args.min_hic_score,
        hic_resolution=args.hic_resolution,
        anchor=args.anchor,
        regions_output=args.regions_output,
    )