"""Shared locus-plot section for the Gene lookup and Gene scores pages."""

import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.locus import blocks, limit_blocks, promoter, snp_positions

MAX_BLOCKS = 12
FLANK = 20_000  # bp shown around the gene and each far-away block


def locus_controls(key):
    """Block-merge distance (kb) shared by every locus plot of a page."""
    c1, c2 = st.columns(2)
    gap = c1.select_slider("Merge sites closer than", [10, 25, 50, 100, 250, 500, 1000], value=100,
                           format_func=lambda v: f"{v} kb", key=f"{key}_gap",
                           help="SNPs closer together than this share one zoomed panel; "
                                "the stretches between panels are cut out.") * 1000
    return gap, c2


def locus_section(bundle, gene, mapping_id, trait_id, gap, key):
    """Render the locus plot of `gene` under `mapping_id`, with SNP p-values of `trait_id`."""
    row = bundle.genes.set_index("gene").loc[gene]
    if pd.isna(row["start"]):
        st.info("This gene has no coordinates in the annotation.")
        return
    snps = bundle.gene_snps(gene)
    snps = snps[snps["mapping_id"].astype(str) == mapping_id]
    pos = snp_positions(snps["snp"], row["chr"])
    if pos.empty:
        st.info("This mapping assigns no SNPs to the gene.")
        return
    pv = bundle.snp_pvalues(trait_id, pos["snp"])
    pos = pos.merge(pv, on="snp", how="left") if len(pv) else pos.assign(p=np.nan)

    g = {"symbol": row["symbol"], "chr": row["chr"], "start": int(row["start"]),
         "end": int(row["end"]), "strand": row["strand"]}
    prom = promoter(g["start"], g["end"], g["strand"])
    anchor = (min(g["start"], prom[0]), max(g["end"], prom[1]))
    spans, anchor_idx = blocks(pos["pos"], anchor, gap, FLANK)
    best = np.array([pos.loc[(pos["pos"] >= s) & (pos["pos"] <= e), "p"].min() for s, e in spans], dtype=float)
    kept, dropped = limit_blocks(spans, anchor_idx, best, MAX_BLOCKS)
    anchor_idx = kept.index(anchor_idx)
    spans = [spans[i] for i in kept]

    near = bundle.genes[(bundle.genes["chr"] == row["chr"]) & bundle.genes["start"].notna()]
    near = near[(near["end"] >= spans[0][0]) & (near["start"] <= spans[-1][1])]
    fig = plots.locus(g, bundle.gene_exons(gene), pos, near[["symbol", "start", "end"]], spans, anchor_idx,
                      title=f"{g['symbol']} · {pos['snp'].nunique()} SNPs in {len(spans)} block"
                            f"{'s' if len(spans) > 1 else ''}")
    chart(st, fig, width="stretch", key=f"{key}_fig")
    notes = []
    if dropped:
        notes.append(f"{dropped} further far-away blocks with weaker SNPs are not shown.")
    if not bundle.has_exons:
        notes.append("This bundle has no exon table; the gene is drawn as one box.")
    if not bundle.has_snp_pvalues or pos["p"].isna().all():
        notes.append("No SNP p-values for this trait in the bundle, so SNPs are not coloured by p.")
    if bundle.has_snp_pvalues and pos["p"].notna().any():
        notes.append(f"{int(pos['p'].notna().sum())} of {len(pos)} SNPs are in the GWAS and carry a p-value; "
                     "grey ticks on the baseline are mapped SNPs the GWAS lacks.")
    notes.append("Promoter = TSS −2 kb to +0.5 kb (shaded); ▼ marks the TSS; the dashed line is p = 5e-8.")
    st.caption(" ".join(notes))
