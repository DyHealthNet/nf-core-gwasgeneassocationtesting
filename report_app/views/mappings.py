import re

import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.data import _fmt
from gwasreport.filters import cascade, multicheck
from gwasreport import order as ordering
from gwasreport.labels import colour_on, mapping_grid, style_mapping, variant_colours
from gwasreport.mapping_overlap import mapping_pair_jaccard
from gwasreport.stats import intersections
from gwasreport.theme import MAX_CATEGORICAL

bundle = st.session_state["bundle"]
ms = bundle.mapping_stats.copy()
for col in ("mapping_type", "pos_window", "eqtl_tissue", "hic_file"):
    ms[col] = ms[col].map(_fmt)
label = dict(zip(ms["mapping_id"], ms["mapping_label"]))

st.title("Mappings")
st.caption("SNP-to-gene mappings independent of any GWAS: how many genes and SNPs each covers "
           "and how much they overlap.")

# One mapping can be highlighted (bold in every plot below). The Overview page sets it too; the copy in
# "_map_focus_keep" survives a visit to another page, which drops the widget's own state.
colored = colour_on()
all_ids = ordering.sort_ids(bundle, ms["mapping_id"].astype(str))
if "map_focus" not in st.session_state:
    st.session_state["map_focus"] = st.session_state.get("_map_focus_keep")
if st.session_state["map_focus"] not in [None, *all_ids]:
    st.session_state["map_focus"] = None
focus = st.selectbox("Highlight mapping", [None, *all_ids], key="map_focus",
                     format_func=lambda i: "None" if i is None else label[i],
                     help="Shown in bold in every plot on this page, with its numbers below.")
st.session_state["_map_focus_keep"] = focus



def styled(mid):
    return style_mapping(label[mid], colored, bold=mid == focus)


disp = {i: styled(i) for i in ms["mapping_id"]}

if focus:
    row = ms[ms["mapping_id"] == focus].iloc[0]
    with st.container(border=True):
        st.subheader("Selected mapping", anchor=False)
        st.markdown(disp[focus], unsafe_allow_html=True)
        m = st.columns(5)
        m[0].metric("Genes", f"{row.n_genes:,.0f}")
        m[1].metric("Unique SNPs", f"{row.n_snps:,.0f}")
        m[2].metric("Gene-SNP pairs", f"{row.n_pairs:,.0f}")
        m[3].metric("Median SNPs/gene", f"{row.snps_per_gene_median:,.0f}")
        m[4].metric("Max SNPs/gene", f"{row.snps_per_gene_max:,.0f}")
        fg = bundle.mapping_genes[bundle.mapping_genes["mapping_id"] == focus].assign(label=disp[focus])
        chart(st, plots.snps_per_gene_box(fg, [disp[focus]]), width="stretch")

with st.expander("Filter mappings", expanded=True):
    filtered, _ = cascade(ms, {"mapping_type": "Mapping type", "pos_window": "Positional window",
                               "eqtl_tissue": "eQTL tissue", "hic_file": "Hi-C tissue"}, "map")
ids = ordering.sort_ids(bundle, filtered["mapping_id"].astype(str))
if not ids:
    st.info("No mapping matches the filters.")
    st.stop()

filtered = filtered.set_index(filtered["mapping_id"].astype(str)).loc[ids]
st.dataframe(filtered[["mapping_label", "mapping_type", "eqtl_tissue", "hic_file", "n_genes", "n_snps", "n_pairs",
                       "snps_per_gene_median", "snps_per_gene_max"]],
             hide_index=True, width="stretch", column_config={
                 "mapping_label": "mapping", "n_genes": "genes", "n_snps": "unique SNPs",
                 "n_pairs": "gene-SNP pairs",
                 "snps_per_gene_median": st.column_config.NumberColumn("median SNPs/gene", format="%.0f"),
                 "snps_per_gene_max": "max SNPs/gene"})

# Mappings are named as in the Compare view: with colours on, a name is the positional part plus coloured source
# tags ("eQTL", "Hi-C", "TOM") in a monospace grid, the legend above a plot says which setting a colour is, and
# the tooltips carry the full name. Colours are fixed over all filtered mappings, so a setting keeps its colour in
# every plot; the grid columns and the legend only list what the plot's own mappings use.
all_colours = variant_colours([label[i] for i in ids]) if colored else {}


def naming(subset):
    """(names {mapping_id: plot label}, legend html, tooltips {plot label: full name}) of these mappings."""
    if not colored:
        return {i: disp[i] for i in subset}, "", None
    return mapping_grid({i: label[i] for i in subset}, focus, all_colours)


names_of, legend, full_of = naming(ids)
mg = bundle.mapping_genes[bundle.mapping_genes["mapping_id"].isin(ids)].copy()
mg["label"] = mg["mapping_id"].map(names_of)
box_ids = ordering.plot_order(st, "map_box_order", ids, metrics={
    "Median SNPs per gene": dict(zip(ms["mapping_id"].astype(str), ms["snps_per_gene_median"]))})
chart(st, plots.snps_per_gene_box(mg, [names_of[i] for i in box_ids]), legend=legend, hover=full_of,
      width="stretch")

ov = bundle.mapping_overlap[bundle.mapping_overlap["mapping_a"].isin(ids)
                            & bundle.mapping_overlap["mapping_b"].isin(ids)]
titles = {
    "gene_jaccard": ("Gene overlap (Jaccard)",
                     "Genes two mappings share ÷ genes in either of them. 1 = same genes, 0 = none in common."),
    "snp_jaccard": ("SNP overlap (Jaccard)",
                    "SNPs two mappings share ÷ SNPs in either of them. 1 = same SNPs, 0 = none in common."),
    "pair_jaccard": ("Gene–SNP pair overlap (Jaccard)",
                     "Gene–SNP pairs two mappings share ÷ pairs in either of them. "
                     "The same SNP mapped to different genes counts as different pairs."),
}


@st.cache_data(show_spinner="Calculating SNP overlap outside gene bodies…", max_entries=4)
def pair_overlap(_bundle, bundle_path, mapping_ids, snp_mtime, gene_mtime, exclude_body, pairs):
    return mapping_pair_jaccard(_bundle.root / "gene_snps.parquet", _bundle.genes, mapping_ids,
                                exclude_body=exclude_body, pairs=pairs)


for col, (metric, (title, blurb)) in zip(
        st.tabs([t for t, _ in titles.values()], key="map_overlap_tab", on_change="rerun"), titles.items()):
    if not col.open:
        continue
    exclude_body = False
    if metric in ("snp_jaccard", "pair_jaccard"):
        exclude_body = col.toggle("Exclude mapped gene bodies", key=f"map_{metric}_exclude_body",
                                  disabled=not bundle.has_snp_lists,
                                  help="Exclude pairs where the SNP lies inside its mapped gene.")
        if not bundle.has_snp_lists:
            col.caption("This calculation requires a report built with --report_snp_lists.")
            if metric == "pair_jaccard":
                continue
    if exclude_body or metric == "pair_jaccard":
        snp_path = bundle.root / "gene_snps.parquet"
        gene_path = bundle.root / "genes.parquet"
        mat, unknown = pair_overlap(bundle, str(bundle.root), tuple(ids), snp_path.stat().st_mtime,
                                    gene_path.stat().st_mtime if gene_path.exists() else None,
                                    exclude_body, metric == "pair_jaccard")
        if exclude_body:
            title = ("Gene–SNP pair" if metric == "pair_jaccard" else "SNP") + " overlap outside mapped gene bodies (Jaccard)"
            blurb = (("Gene–SNP pairs where the SNP is outside its mapped gene body." if metric == "pair_jaccard"
                      else "Unique SNPs outside the body of at least one gene they map to.")
                     + " Pairs without usable SNP or gene coordinates are excluded.")
        if unknown:
            col.caption(f"{unknown:,} gene–SNP pairs had missing or invalid coordinates and were excluded.")
    else:
        mat = ov.pivot(index="mapping_a", columns="mapping_b", values=metric).reindex(index=ids, columns=ids)
    mat.index, mat.columns = mat.index.astype(str), mat.columns.astype(str)
    heat_ids = ordering.plot_order(col, f"map_{metric}_order", ids, clusters={"this overlap": mat})
    mat = mat.reindex(index=heat_ids, columns=heat_ids)
    mat.index = [names_of[i] for i in mat.index]
    mat.columns = [names_of[i] for i in mat.columns]
    col.caption(blurb)
    chart(col, plots.heatmap(mat, title, colorbar_title="Jaccard", square=len(ids) <= 40, max_side=760),
          legend=legend, hover=full_of, width="stretch")

st.subheader("Shared mapped genes", anchor=False)
default = ids[:min(len(ids), 6)]
kinds = {"positional only": lambda t: not re.search(r"\b(EQTL|HIC|TOM)\b", t),
         "eQTL": lambda t: "EQTL" in t, "Hi-C": lambda t: "HIC" in t, "TOM": lambda t: "TOM" in t}
picked = multicheck("Mappings in the UpSet plot", ids, key="map_upset", default=default, format_func=label.get,
                    max_selections=30, groups={k: [i for i in ids if f(label[i])] for k, f in kinds.items()})
if len(picked) >= 2:
    up_names, up_legend, up_full = naming(picked)
    sets = {up_names[i]: set(mg.loc[(mg["mapping_id"] == i) & (mg["n_snps"] > 0), "gene"]) for i in picked}
    c1, c2 = st.columns(2)
    max_bars = c1.slider("Maximum bars", 5, 60, 30, key="map_bars")
    sort_by = c2.radio("Sort by", ["size", "degree"], horizontal=True, key="map_sort",
                       format_func={"size": "size", "degree": "number of sets"}.get,
                       help="Size: largest intersections first. Number of sets: genes in one set only first, "
                            "then those shared by two, and so on.")
    inter, names = intersections(sets, max_bars=max_bars, sort_by=sort_by)
    st.caption("Genes with at least one mapped SNP. A larger window can add genes: a gene that has no SNP "
               "inside it gets one once SNPs just outside count.")
    chart(st, plots.upset(inter, names, {k: len(v) for k, v in sets.items()}, hover=up_full,
                          title="Genes with at least one mapped SNP"), legend=up_legend, hover=up_full, width="content")
else:
    st.info("Pick at least two mappings.")
