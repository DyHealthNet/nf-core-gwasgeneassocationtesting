import pandas as pd
import streamlit as st

from gwasreport import order as ordering, plots
from gwasreport.chart import chart
from gwasreport.filters import publish, seed
from gwasreport.labels import link_style
from gwasreport.stats import significant

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
runs = bundle.runs.set_index("run_id")

st.title("Gene scores")
first = (runs.index[runs["method"] == "magma"].tolist() or runs.index.tolist())[0]
seed("gs_run", first)
if st.session_state["gs_run"] not in runs.index:
    st.session_state["gs_run"] = first
run_ids = ordering.sort_runs(bundle, bundle.runs, ("gwas", "mapping", "method"))["run_id"].tolist()
run = st.selectbox("Run", run_ids, key="gs_run", format_func=lambda r: runs.loc[r, "run_label"])
publish("gs_run")
label = runs.loc[run, "run_label"]


def run_table(run_id):
    sc = bundle.run_scores(run_id).copy()
    sc["q"] = bundle.run_qvalues(run_id)
    sc["sig"] = significant(bundle, run_id, sig)
    sc = sc.join(bundle.genes.set_index("gene")[["symbol", "chr", "start"]], how="left")
    sc["symbol"] = sc["symbol"].fillna(pd.Series(sc.index, index=sc.index))
    return sc.reset_index()


main = run_table(run)


def open_gene(gene):
    st.session_state["gene_q"] = gene
    st.session_state["lookup_gwas"] = bundle.runs.loc[bundle.runs["run_id"] == run, "gwas"].iloc[0]
    st.switch_page("views/gene_lookup.py")


st.subheader("Manhattan plot", anchor=False)
st.caption("Click a gene to open it in Gene lookup.")
c1, c2 = st.columns([3, 1])
highlight_txt = c1.text_input("Highlight genes (symbols or IDs, comma-separated)")
label_top = c2.slider("Label top hits", 0, 40, 10,
                      help="Labels the strongest significant genes, at most one per locus: a gene next to an "
                           "already labelled one (within 3 % of the genome width) is skipped. So these are the "
                           "best gene of each region, not simply the N lowest p-values.")
wanted = {t.strip().upper() for t in highlight_txt.split(",") if t.strip()}
highlight = main.loc[main["symbol"].str.upper().isin(wanted) | main["gene"].str.upper().isin(wanted), "gene"]
threshold = main.loc[main["sig"], "p"].max() if main["sig"].any() else None
event = chart(st, plots.manhattan(main, threshold, label_top, set(highlight),
                                  title=f"{label} · {int(main['sig'].sum())} significant"),
              key=f"gs_manh_{run}", on_select="rerun", selection_mode="points", width="stretch")
pts = event.selection.points if event and event.selection else []
if pts and pts[0].get("customdata") is not None:
    open_gene(pts[0]["customdata"][1])
if wanted and highlight.empty:
    st.caption("None of the highlighted genes were scored in this run.")

st.subheader("QQ plot", anchor=False)
chart(st, plots.qq({label: main["p"]}, {label: runs.loc[run, "lambda_gc"]}), width="stretch")
st.caption("The dashed diagonal is what null p-values would give; the dotted lines are its pointwise 95 % band "
           "(the k-th smallest of n null p-values follows Beta(k, n−k+1)). Points along the diagonal that leave "
           "the band only at the top are signal; points that leave it early mean inflated statistics. "
           "λ GC is the median 1-df χ² of the gene p-values over its null median: values far above 1 point to "
           "inflation (e.g. no LD correction), though polygenic traits also raise it somewhat.")

st.subheader("Top genes", anchor=False)
scope = "protein-coding genes" if st.session_state.get("coding_only") else "genes"
t = main.sort_values("p")
total = len(t)
top = max(20, total)
n = st.slider("Rows shown", 10, top, min(100, top), step=10, key="gs_rows")
st.caption(f"{total:,} {scope} scored in this run, {int(t['sig'].sum()):,} significant ({sig.describe()}). "
           f"Showing the {min(n, total):,} with the lowest p; the CSV has all {total:,}. "
           "Click a gene symbol or ID to open it in Gene lookup.")
shown = t.head(n)[["symbol", "gene", "chr", "start", "nsnps", "zstat", "p", "q", "sig"]]
# Selecting a single cell (no row-checkbox column) tells us which gene was clicked.
# The two clickable columns are drawn in the link colour (the grid only knows cell text colours).
event = st.dataframe(link_style(shown), hide_index=True, width="stretch", height=420, key=f"gs_tbl_{run}",
                     on_select="rerun", selection_mode="single-cell", column_config={
    "p": st.column_config.NumberColumn(format="%.2e"),
    "q": st.column_config.NumberColumn("q (BH)", format="%.2e"),
    "zstat": st.column_config.NumberColumn("Z", format="%.2f"),
    "sig": st.column_config.CheckboxColumn("significant"),
})
for row, col in event.selection.cells:
    if col in ("symbol", "gene"):
        open_gene(shown.iloc[row]["gene"])
st.download_button("Download all genes (CSV)", t.to_csv(index=False).encode(),
                   f"{run}_genes.csv", "text/csv", key="gs_dl")
