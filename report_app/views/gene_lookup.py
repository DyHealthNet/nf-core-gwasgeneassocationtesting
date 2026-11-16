from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import order as ordering, plots
from gwasreport.chart import chart
from gwasreport.filters import keep, publish, restore, seed
from gwasreport.reference import configured_lists, match, match_weights, read_table, read_weights
from gwasreport.stats import significant
from gwasreport.locus_ui import track_section
from gwasreport.suggest import CATEGORIES, suggestions

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
genes = bundle.genes


SUGGEST_COLS = 4
# The open gene and its settings, kept over page switches
KEPT = ["gene_q", "lookup_match", "lookup_gwas", "lookup_track_method", "lookup_track_mapping", "lookup_track_gap"]


def _reference():
    """(name, gene ids, {gene id: weight}) of the reference list in use, else None. As on the Reference page:
    the list loaded there, or the first one given at start"""
    loaded, weights = st.session_state.get("ref_genes"), st.session_state.get("ref_weights", {})
    if loaded is None and "ref_genes" not in st.session_state:
        presets = configured_lists()
        if presets:
            name, path = next(iter(presets.items()))
            data = path.read_bytes()
            loaded, weights = (name, read_table(data)), read_weights(data)
    if not loaded:
        return None
    ids, _ = match(loaded[1], genes)
    return (loaded[0], frozenset(ids), match_weights(weights or {}, genes)) if ids else None


@st.cache_data(show_spinner="Finding genes worth a look…", max_entries=8)
def _suggestions(_bundle, revision, root, n_scores, sig, reference, code_version):
    return suggestions(_bundle, sig, reference)


def _open(pill_key, table):
    """A suggestion was clicked: show that gene in the run that suggested it"""
    i = st.session_state.get(pill_key)
    st.session_state[pill_key] = None
    if i is None:
        return
    r = table.loc[int(i)]
    st.session_state["gene_q"] = bundle.symbol.get(r["gene"], r["gene"])
    st.session_state["lookup_match"] = r["gene"]
    st.session_state["lookup_gwas"] = r["gwas"]
    st.session_state["lookup_track_method"] = r["method_label"]
    st.session_state["lookup_track_mapping"] = r["mapping_id"]


def suggestion_panel(gwas):
    """The suggestions for one GWAS: one row of gene pills per category"""
    ref = _reference()
    table = _suggestions(bundle, bundle.revision, str(bundle.root), len(bundle.scores), sig, ref[1] if ref else None,
                         (Path(__file__).parent.parent / "gwasreport" / "suggest.py").stat().st_mtime)
    table = table[table["gwas"] == gwas]
    if table.empty:
        st.caption("No suggestions for this GWAS and significance rule.")
        return
    cats = [c for c in CATEGORIES if (table["category"] == c).any()]
    cols = st.columns(SUGGEST_COLS)
    for n, cat in enumerate(cats):
        name, meaning = CATEGORIES[cat]
        rows = table[table["category"] == cat]
        key = f"suggest_{cat}"
        cols[n % SUGGEST_COLS].pills(
            name, [str(i) for i in rows.index], key=key, help=meaning,
            format_func=lambda i: bundle.symbol.get(table.loc[int(i), "gene"], table.loc[int(i), "gene"]),
            on_change=_open, args=(key, table))
    note = f"Significant = {sig.describe()}. A click opens the gene in the run that makes it interesting."
    if ref:
        note += f" Reference list: {ref[0]}."
    st.caption(note)


st.title("Gene lookup")
restore(*(KEPT if "gene_q" not in st.session_state else ["lookup_track_gap"]))
seed("gene_q", "")
keep(*KEPT)
c1, c2 = st.columns([2, 1])
query = c1.text_input("Gene symbol or Ensembl ID", key="gene_q", placeholder="e.g. DRD2 or ENSG00000149295")
publish("gene_q")
gwas = c2.selectbox("GWAS", ordering.gwas(bundle, bundle.runs["gwas"]), key="lookup_gwas",
                    help="Suggestions, plots and tables of this page are for this GWAS.")
if not query.strip():
    st.subheader("Genes worth a look", anchor=False)
    suggestion_panel(gwas)
    st.stop()
with st.expander("Genes worth a look"):
    suggestion_panel(gwas)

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
ref = _reference()
if ref:
    if choice in ref[1]:
        weight = ref[2].get(choice)
        st.badge(f"In reference list {ref[0]}" + (f" · weight {weight:g}" if weight is not None else ""),
                 icon=":material/check:", color="green")
    else:
        st.badge(f"Not in reference list {ref[0]}", icon=":material/close:", color="gray")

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
    mat = mat[ordering.methods(mat.columns)]
    mean = "−log10 p (mean over methods)"
    rows = ordering.plot_order(st, "lookup_heat_order", ordering.sort_labels(bundle, mat.index),
                               metrics={mean: mat.mean(axis=1).to_dict(),
                                        **{f"−log10 p · {m}": mat[m].to_dict() for m in mat.columns}})
    mat = mat.loc[rows]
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
