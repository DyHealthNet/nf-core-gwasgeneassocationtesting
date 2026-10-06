import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.data import CORE_DIMS
from gwasreport.stats import n_significant

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
runs = bundle.runs.copy()
runs["n_sig"] = n_significant(bundle, runs["run_id"], sig).reindex(runs["run_id"]).to_numpy()

st.title("GWAS gene association report")
st.caption(f"Pipeline {bundle.meta.get('pipeline_version', '?')} · data built {bundle.meta.get('created', '?')}")

c = st.columns(5)
c[0].metric("GWAS", runs["gwas"].nunique())
c[1].metric("Mappings", runs["mapping_id"].nunique())
c[2].metric("Methods", runs["method"].nunique())
c[3].metric("Runs", len(runs))
c[4].metric("Genes scored", bundle.scores["gene"].nunique())

st.subheader("All runs")
query = st.text_input("Filter runs", placeholder="e.g. PGC2 eQTL Cortex",
                      help="Every word must appear in the GWAS, method, mapping, mapping type or tissue.")
SEARCHED = ["run_id", "run_label", "gwas", "method_label", "mapping_type", "tissue", "tissue_group",
            "mapping_label"]


def _norm(text):
    # Labels write "Brain Cortex" where tissues say "Brain_Cortex"; match either spelling.
    return text.lower().replace("_", " ")


haystack = runs[[c for c in SEARCHED if c in runs]].astype(str).agg(" | ".join, axis=1).map(_norm)
keep = pd.Series(True, index=runs.index)
for token in query.split():
    keep &= haystack.str.contains(_norm(token), regex=False)
view = runs[keep]
cols = ["run_id", "gwas", "method_label", "mapping_type", "tissue", "mapping_label",
        "n_genes", "n_sig", "n_bonf", "lambda_gc", "min_p"]
st.dataframe(view[cols], hide_index=True, width="stretch", column_config={
    "method_label": "method", "n_sig": st.column_config.NumberColumn("significant (current rule)"),
    "n_bonf": st.column_config.NumberColumn("Bonferroni 0.05"),
    "lambda_gc": st.column_config.NumberColumn("λ GC", format="%.2f"),
    "min_p": st.column_config.NumberColumn("min p", format="%.2e"),
})
if query.strip():
    st.caption(f"{len(view)} of {len(runs)} runs match.")

st.subheader("Available comparisons")
core = [d for d in CORE_DIMS if d in bundle.varying_dims and d != "tissue"]
rows = []
for dim in core:
    others = [d for d in core if d != dim and not (dim == "tissue_group" and d == "tissue")]
    groups = runs.groupby(others, dropna=False)[dim].nunique() if others else pd.Series([runs[dim].nunique()])
    usable = groups[groups >= 2]
    rows.append({"Compare across": CORE_DIMS[dim], "comparable groups": len(usable),
                 "largest group (levels)": int(usable.max()) if len(usable) else 0})
st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
st.caption("Groups hold every other core dimension (GWAS, method, mapping type, tissue group) fixed. "
           "Open **Compare** to explore them.")

st.subheader("Significant genes per run")
st.caption(f"Rule: {sig.describe()}. Change it in the sidebar.")
gwas_list = sorted(runs["gwas"].unique())
for tab, gwas in zip(st.tabs(gwas_list), gwas_list):
    sub = runs[runs["gwas"] == gwas]
    mat = sub.pivot_table(index="mapping_label", columns="method_label", values="n_sig", aggfunc="first")
    order = sub.drop_duplicates("mapping_label").sort_values(["mapping_type", "tissue"])["mapping_label"]
    mat = mat.reindex(order)
    tab.plotly_chart(plots.heatmap(mat, f"{gwas}: significant genes", zmin=0,
                                   zmax=max(1, float(mat.max().max())), fmt=".0f",
                                   colorbar_title="genes"), width="stretch")
