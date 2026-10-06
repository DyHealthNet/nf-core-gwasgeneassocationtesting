import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.data import _fmt
from gwasreport.filters import cascade
from gwasreport.stats import intersections
from gwasreport.theme import MAX_CATEGORICAL

bundle = st.session_state["bundle"]
ms = bundle.mapping_stats.copy()
for col in ("mapping_type", "tissue_group", "tissue"):
    ms[col] = ms[col].map(_fmt)
label = dict(zip(ms["mapping_id"], ms["mapping_label"]))

st.title("Mappings")
st.caption("SNP-to-gene mappings independent of any GWAS: how many genes and SNPs each covers "
           "and how much they overlap.")

with st.expander("Filter mappings", expanded=True):
    filtered, _ = cascade(ms, {"mapping_type": "Mapping type", "tissue_group": "Tissue group",
                               "tissue": "Tissue"}, "map")
ids = filtered.sort_values(["mapping_type", "tissue"])["mapping_id"].tolist()
if not ids:
    st.info("No mapping matches the filters.")
    st.stop()

st.dataframe(filtered[["mapping_label", "mapping_type", "tissue", "n_genes", "n_snps", "n_pairs",
                       "snps_per_gene_median", "snps_per_gene_max"]],
             hide_index=True, width="stretch", column_config={
                 "mapping_label": "mapping", "n_genes": "genes", "n_snps": "unique SNPs",
                 "n_pairs": "gene-SNP pairs",
                 "snps_per_gene_median": st.column_config.NumberColumn("median SNPs/gene", format="%.0f"),
                 "snps_per_gene_max": "max SNPs/gene"})

mg = bundle.mapping_genes[bundle.mapping_genes["mapping_id"].isin(ids)].copy()
mg["label"] = mg["mapping_id"].map(label)
by_median = st.toggle("Order boxes by median SNPs per gene", key="map_box_median")
st.plotly_chart(plots.snps_per_gene_box(mg, [label[i] for i in ids], by_median=by_median),
                width="stretch")

ov = bundle.mapping_overlap[bundle.mapping_overlap["mapping_a"].isin(ids)
                            & bundle.mapping_overlap["mapping_b"].isin(ids)]
titles = {"gene_jaccard": "Gene overlap (Jaccard)", "snp_jaccard": "SNP overlap (Jaccard)"}
for col, (metric, title) in zip(st.tabs(list(titles.values())), titles.items()):
    mat = ov.pivot(index="mapping_a", columns="mapping_b", values=metric).reindex(index=ids, columns=ids)
    mat.index = [label[i] for i in mat.index]
    mat.columns = [label[i] for i in mat.columns]
    col.plotly_chart(plots.heatmap(mat, title, colorbar_title="Jaccard"), width="stretch")

st.subheader("Shared mapped genes")
default = ids[:min(len(ids), 6)]
picked = st.multiselect("Mappings in the UpSet plot", ids, default=default, format_func=label.get,
                        max_selections=12)
if len(picked) >= 2:
    sets = {label[i]: set(mg.loc[(mg["mapping_id"] == i) & (mg["n_snps"] > 0), "gene"]) for i in picked}
    c1, c2 = st.columns(2)
    max_bars = c1.slider("Maximum bars", 5, 60, 30, key="map_bars")
    sort_by = c2.radio("Sort by", ["size", "degree"], horizontal=True, key="map_sort")
    inter, names = intersections(sets, max_bars=max_bars, sort_by=sort_by)
    st.plotly_chart(plots.upset(inter, names, {k: len(v) for k, v in sets.items()},
                                title="Genes with at least one mapped SNP"), width="stretch")
else:
    st.info("Pick at least two mappings.")
