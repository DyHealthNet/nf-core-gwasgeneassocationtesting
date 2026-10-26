import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.filters import run_picker
from gwasreport.labels import link_style
from gwasreport.stats import significant
from gwasreport.theme import MAX_SCATTER_SERIES
from gwasreport.locus_ui import locus_controls, locus_section

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
runs = bundle.runs.set_index("run_id")

st.title("Gene scores")
first = runs.index[runs["method"] == "magma"][:1].tolist() or runs.index[:1].tolist()
picked = run_picker(bundle, "gs_runs", "Runs",
                    max_selections=MAX_SCATTER_SERIES, default=first)
if not picked:
    st.info("Pick at least one run.")
    st.stop()


def run_table(run_id):
    sc = bundle.run_scores(run_id).copy()
    sc["q"] = bundle.run_qvalues(run_id)
    sc["sig"] = significant(bundle, run_id, sig)
    sc = sc.join(bundle.genes.set_index("gene")[["symbol", "chr", "start"]], how="left")
    sc["symbol"] = sc["symbol"].fillna(pd.Series(sc.index, index=sc.index))
    return sc.reset_index()


main = run_table(picked[0])


def open_gene(gene):
    st.session_state["gene_q"] = gene
    st.switch_page("views/gene_lookup.py")


c1, c2 = st.columns([3, 1])
highlight_txt = c1.text_input("Highlight genes (symbols or IDs, comma-separated)")
label_top = c2.slider("Label top hits", 0, 40, 10,
                      help="Labels the strongest significant genes, at most one per locus: a gene next to an "
                           "already labelled one (within 3 % of the genome width) is skipped. So these are the "
                           "best gene of each region, not simply the N lowest p-values.")
wanted = {t.strip().upper() for t in highlight_txt.split(",") if t.strip()}
st.subheader("Manhattan plot", anchor=False)
st.caption("Click a gene to open it in Gene lookup.")
for tab, r in zip(st.tabs([runs.loc[r, "run_label"] for r in picked]), picked):
    t = main if r == picked[0] else run_table(r)
    highlight = t.loc[t["symbol"].str.upper().isin(wanted) | t["gene"].str.upper().isin(wanted), "gene"]
    threshold = t.loc[t["sig"], "p"].max() if t["sig"].any() else None
    event = chart(tab, plots.manhattan(t, threshold, label_top, set(highlight),
                                       title=f"{runs.loc[r, 'run_label']} · {int(t['sig'].sum())} significant"),
                  key=f"gs_manh_{r}", on_select="rerun", selection_mode="points", width="stretch")
    pts = event.selection.points if event and event.selection else []
    if pts and pts[0].get("customdata") is not None:
        open_gene(pts[0]["customdata"][1])
    if wanted and highlight.empty:
        tab.caption("None of the highlighted genes were scored in this run.")

pvals = {runs.loc[r, "run_label"]: bundle.run_scores(r)["p"] for r in picked}
lambdas = {runs.loc[r, "run_label"]: runs.loc[r, "lambda_gc"] for r in picked}
chart(st, plots.qq(pvals, lambdas), width="stretch")
st.caption("λ GC is the median 1-df χ² of the gene p-values over its null median. "
           "Values far above 1 mean inflated gene statistics (e.g. no LD correction).")

st.subheader("Top genes", anchor=False)
scope = "protein-coding genes" if st.session_state.get("coding_only") else "genes"
for tab, r in zip(st.tabs([runs.loc[r, "run_label"] for r in picked]), picked):
    t = run_table(r).sort_values("p")
    total = len(t)
    top = max(20, total)
    n = tab.slider("Rows shown", 10, top, min(100, top), step=10, key=f"gs_rows_{r}")
    tab.caption(f"{total:,} {scope} scored in this run, {int(t['sig'].sum()):,} significant ({sig.describe()}). "
                f"Showing the {min(n, total):,} with the lowest p; the CSV has all {total:,}. "
                "Click a gene symbol or ID to open it in Gene lookup.")
    shown = t.head(n)[["symbol", "gene", "chr", "start", "nsnps", "zstat", "p", "q", "sig"]]
    # Selecting a single cell (no row-checkbox column) tells us which gene was clicked.
    # The two clickable columns are drawn in the link colour (the grid only knows cell text colours).
    event = tab.dataframe(link_style(shown), hide_index=True, width="stretch", height=420, key=f"gs_tbl_{r}",
                          on_select="rerun", selection_mode="single-cell", column_config={
        "p": st.column_config.NumberColumn(format="%.2e"),
        "q": st.column_config.NumberColumn("q (BH)", format="%.2e"),
        "zstat": st.column_config.NumberColumn("Z", format="%.2f"),
        "sig": st.column_config.CheckboxColumn("significant"),
    })
    for row, col in event.selection.cells:
        if col in ("symbol", "gene"):
            open_gene(shown.iloc[row]["gene"])
    tab.download_button("Download all genes (CSV)", t.to_csv(index=False).encode(),
                        f"{r}_genes.csv", "text/csv", key=f"gs_dl_{r}")

if bundle.has_snp_lists:
    st.subheader("Loci of the top genes")
    st.caption(f"The SNPs the first selected run's mapping assigns to its best-scoring genes ({runs.loc[picked[0], 'run_label']}).")
    top_n = st.slider("Genes", 1, 20, 5, key="gs_loci_n")
    gap, _ = locus_controls("gs")
    top = main.sort_values("p").head(top_n)
    for i, g in enumerate(top.itertuples()):
        with st.expander(f"{i + 1}. {g.symbol} · p = {g.p:.2e}", expanded=i == 0):
            locus_section(bundle, g.gene, str(runs.loc[picked[0], "mapping_id"]),
                          runs.loc[picked[0], "trait_id"], gap, f"gs_{g.gene}")
