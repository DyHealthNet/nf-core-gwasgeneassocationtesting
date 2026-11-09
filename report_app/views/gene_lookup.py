import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.filters import keep, publish, restore, seed
from gwasreport.stats import significant
from gwasreport.locus_ui import track_section

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
genes = bundle.genes


# The open gene and its settings, kept over page switches
KEPT = ["gene_q", "lookup_match", "lookup_gwas", "lookup_track_method", "lookup_track_mapping", "lookup_track_gap"]


st.title("Gene lookup")
restore(*(KEPT if "gene_q" not in st.session_state else ["lookup_track_gap"]))
seed("gene_q", "")
keep(*KEPT)
c1, c2 = st.columns([2, 1])
query = c1.text_input("Gene symbol or Ensembl ID", key="gene_q", placeholder="e.g. DRD2 or ENSG00000149295")
publish("gene_q")
gwas = c2.selectbox("GWAS", sorted(bundle.runs["gwas"].unique()), key="lookup_gwas",
                    help="Plots and tables of this page are for this GWAS.")
if not query.strip():
    st.info("Type a gene to see its scores in every run and mapping.")
    st.stop()

q = query.strip().upper()
sym = genes["symbol"].str.upper()
exact = genes[(sym == q) | (genes["gene"].str.upper() == q)]
partial = genes[sym.str.startswith(q) | genes["gene"].str.upper().str.startswith(q)]
matches = pd.concat([exact, partial]).drop_duplicates("gene").head(50)
if matches.empty:
    st.warning("No gene matches.")
    st.stop()
if st.session_state.get("lookup_match") not in set(matches["gene"]):
    st.session_state.pop("lookup_match", None)
choice = st.selectbox("Matches", matches["gene"], key="lookup_match",
                      format_func=lambda g: f"{bundle.symbol.get(g, g)} ({g})")
g = genes.set_index("gene").loc[choice]
st.subheader(f"{g['symbol']} · {choice}")
st.caption(f"chr{g['chr']}:{g['start']:,}–{g['end']:,} ({g['strand']})" if pd.notna(g["start"]) else "")

hits = bundle.scores[bundle.scores["gene"] == choice].merge(bundle.runs, on="run_id")
hits = hits[hits["gwas"] == gwas]
if hits.empty:
    st.info(f"No run of {gwas} scored this gene; none of its mappings assigned SNPs to it.")
else:
    track_section(bundle, choice, gwas, sig, key="lookup_track")
    hits["significant"] = [bool(significant(bundle, r, sig).get(choice, False)) for r in hits["run_id"]]
    hits["-log10 p"] = -np.log10(hits["p"].clip(lower=1e-300))
    st.markdown(f"Significant in **{int(hits['significant'].sum())} of {len(hits)}** runs of {gwas} "
                f"({sig.describe()}).")
    mat = hits.pivot_table(index="mapping_label", columns="method_label", values="-log10 p", aggfunc="first")
    chart(st, plots.gene_heatmap(mat, f"{g['symbol']} in {gwas}"), width="stretch")
    st.dataframe(hits[["mapping_label", "mapping_type", "eqtl_tissue", "hic_file", "method_label",
                       "nsnps", "zstat", "p", "significant"]].sort_values("p"),
                 hide_index=True, width="stretch", column_config={
                     "mapping_label": "mapping", "method_label": "method",
                     "zstat": st.column_config.NumberColumn("Z", format="%.2f"),
                     "p": st.column_config.NumberColumn(format="%.2e"),
                     "significant": st.column_config.CheckboxColumn()})

st.subheader("Mappings")
used = set(bundle.runs.loc[bundle.runs["gwas"] == gwas, "mapping_id"].astype(str))
ms = bundle.mapping_stats[bundle.mapping_stats["mapping_id"].astype(str).isin(used)].set_index("mapping_id")
mapped = bundle.mapping_genes[bundle.mapping_genes["gene"] == choice].set_index("mapping_id")["n_snps"]
table = pd.DataFrame({"mapping": ms["mapping_label"], "type": ms["mapping_type"],
                      "SNPs mapped to gene": mapped.reindex(ms.index).fillna(0).astype(int)})
st.dataframe(table.sort_values("SNPs mapped to gene", ascending=False), hide_index=True, width="stretch")
keep(*KEPT)
