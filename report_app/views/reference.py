import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.labels import colour_toggle, link_style, order_key, style_mapping
from gwasreport.reference import (LIST_SUFFIXES, configured_lists, gained_lost, match, read_table, summary,
                                  tokens)

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]

st.title("Reference genes")
st.caption("Check the mappings against genes the literature already links to the trait. Pick a baseline mapping: "
           "for every other mapping, the genes it calls significant and the baseline does not are *gained*, "
           "the reverse *lost*. A mapping that gains more reference genes than chance would give finds "
           "plausible genes the baseline misses.")


def _use(name, names):
    st.session_state["ref_genes"] = (name, names)


def _from_upload():
    up = st.session_state.get("ref_upload")
    if up is not None:
        _use(up.name, read_table(up.getvalue()))


def _from_paste():
    if st.session_state.get("ref_paste", "").strip():
        _use("pasted list", tokens(st.session_state["ref_paste"]))


def _from_preset(presets):
    name = st.session_state.get("ref_preset")
    if name in presets:
        _use(name, read_table(presets[name].read_bytes()))


def _clear():
    st.session_state["ref_genes"] = None  # None, not absent: a preset is not loaded again by itself


def load_list():
    """The reference list in use. Lists given at start (`--reference`) are offered first and the first one is
    loaded; picking another one, uploading or pasting replaces it. It survives a visit to another page."""
    presets = configured_lists()
    if "ref_genes" not in st.session_state and presets:
        st.session_state["ref_preset"] = next(iter(presets))
        _from_preset(presets)
    with st.expander("Reference list", expanded=not st.session_state.get("ref_genes")):
        if presets:
            if st.session_state.get("ref_preset") not in presets:
                st.session_state["ref_preset"] = next(iter(presets))
            st.selectbox("List given at start", list(presets), key="ref_preset", on_change=_from_preset,
                         args=(presets,), help="From `--reference <file or folder>` or GWAS_REPORT_REFERENCE.")
        st.file_uploader("Upload a gene list", type=[s.lstrip(".") for s in LIST_SUFFIXES], key="ref_upload",
                         on_change=_from_upload,
                         help="One gene per line, or a CSV / TSV with a column named gene, symbol or "
                              "ensembl_id (else the first column is used). Gene symbols or Ensembl ids.")
        st.text_area("…or paste gene symbols / Ensembl ids", key="ref_paste", height=90, on_change=_from_paste,
                     placeholder="DRD2, GRIN2A, CACNA1C …")
        if st.session_state.get("ref_genes"):
            st.button("Clear list", type="tertiary", on_click=_clear)
    return st.session_state.get("ref_genes")


loaded = load_list()
if not loaded:
    st.info("Upload or paste a list of reference genes for this trait, e.g. from OMIM, the GWAS Catalog, "
            "a rare-variant burden study or a TWAS, or start the app with `-- --reference <file or folder>`.")
    st.stop()
name, names = loaded
reference, missing = match(names, bundle.genes)
msg = f"**{name}**: {len(reference):,} genes matched"
if missing:
    msg += f", {len(missing):,} names not found in the gene annotation"
st.markdown(msg + ".")
if missing:
    with st.expander("Names not found"):
        st.write(", ".join(missing[:500]) + (" …" if len(missing) > 500 else ""))
if not reference:
    st.stop()

# A reference list belongs to one trait, and runs are only comparable with the same scoring method.
runs = bundle.runs
c1, c2, c3 = st.columns(3)
gwas = c1.selectbox("GWAS", sorted(runs["gwas"].unique()), key="ref_gwas")
methods = sorted(runs.loc[runs["gwas"] == gwas, "method_label"].unique(), key=lambda m: (m != "MAGMA", m))
method = c2.selectbox("Method", methods, key="ref_method")
runs = runs[(runs["gwas"] == gwas) & (runs["method_label"] == method)].copy()
runs["_order"] = [order_key(m, False) for m in runs["mapping_label"]]
runs = runs.sort_values(["_order", "mapping_label"])
mapping_of = dict(zip(runs["run_id"], runs["mapping_label"]))
positional = runs.loc[runs["mapping_type"].str.lower() == "positional", "run_id"].tolist()
default = next((r for r in positional if mapping_of[r] == "U10D10"), (positional or list(runs["run_id"]))[0])
if st.session_state.get("ref_base") not in mapping_of:  # first visit, or another GWAS / method
    st.session_state["ref_base"] = default
base = c3.selectbox("Baseline mapping", list(runs["run_id"]), format_func=mapping_of.get, key="ref_base",
                    help="Usually the plain positional mapping; the others are measured against it.")
if len(runs) < 2:
    st.info("This GWAS and method have only one mapping, so there is nothing to compare.")
    st.stop()

colored = colour_toggle()


@st.cache_data(show_spinner="Comparing with the reference…", max_entries=8)
def table(_bundle, run_ids, base, sig, reference, coding):
    return summary(_bundle, _bundle.runs.set_index("run_id", drop=False).loc[list(run_ids)], base, sig,
                   set(reference))


res = table(bundle, tuple(runs["run_id"]), base, sig, frozenset(reference),
            bool(st.session_state.get("coding_only")))
res["mapping"] = res["run_id"].map(mapping_of)
others = res[res["run_id"] != base]

st.subheader("Gained and lost reference genes", anchor=False)
fig = plots.reference_balance([style_mapping(m, colored) for m in others["mapping"]],
                              others["gained_in_ref"].tolist(), others["lost_in_ref"].tolist(),
                              others["gained_expected"].tolist(),
                              f"Against {mapping_of[base]} ({sig.describe()})")
chart(st, fig, width="stretch")
st.caption("Bars: reference genes a mapping calls significant and the baseline does not (right), or the other "
           "way round (left). The black tick is how many of the gained genes would be reference genes by chance: "
           "the gained genes times the reference's share of the genes both runs scored. A bar well past its tick "
           "is a real gain; a bar at its tick only reflects that the mapping calls more genes.")

st.subheader("Per mapping", anchor=False)
show = res[["mapping", "significant", "sig_in_ref", "sig_ref_share", "gained", "gained_in_ref",
            "gained_expected", "enrichment", "p", "lost", "lost_in_ref"]]
st.dataframe(show, hide_index=True, width="stretch", column_config={
    "significant": st.column_config.NumberColumn("significant", help="Genes the run calls significant."),
    "sig_in_ref": st.column_config.NumberColumn("in reference"),
    "sig_ref_share": st.column_config.NumberColumn("share in ref.", format="percent",
                                                   help="Share of the significant genes that are reference genes."),
    "gained": st.column_config.NumberColumn("gained", help="Significant here, not in the baseline."),
    "gained_in_ref": st.column_config.NumberColumn("gained in ref."),
    "gained_expected": st.column_config.NumberColumn("expected", format="%.1f",
                                                     help="Gained reference genes expected by chance."),
    "enrichment": st.column_config.NumberColumn("enrichment", format="%.2f×",
                                                help="Gained in reference / expected."),
    "p": st.column_config.NumberColumn("p", format="%.1e",
                                       help="One-sided hypergeometric test: are the gained genes richer in "
                                            "reference genes than the genes both runs scored?"),
    "lost": st.column_config.NumberColumn("lost", help="Significant in the baseline, not here."),
    "lost_in_ref": st.column_config.NumberColumn("lost in ref."),
})
st.caption(f"{len(reference):,} reference genes. Gained and lost are counted on the genes both the mapping and "
           "the baseline scored; significance is called on each run's full result. The p-values are not "
           "corrected for the number of mappings. Literature lists often come from earlier GWAS with positional "
           "mapping, which favours the baseline: the gained genes are the fairer test.")

st.subheader("Genes", anchor=False)
c1, c2, c3 = st.columns([3, 1, 1])
# By default the mapping that gains the most reference genes beyond chance.
best = others.assign(_gain=others["gained_in_ref"] - others["gained_expected"]).sort_values("_gain").iloc[-1]
if st.session_state.get("ref_pick") not in set(others["run_id"]):
    st.session_state["ref_pick"] = best["run_id"]
pick = c1.selectbox("Mapping", others["run_id"].tolist(), format_func=mapping_of.get, key="ref_pick")
side = c2.radio("Genes", ["gained", "lost"], horizontal=True, key="ref_side")
only_ref = c3.toggle("Reference genes only", value=True, key="ref_only")
gained, lost, _, _ = gained_lost(bundle, base, pick, sig, reference)
chosen = gained if side == "gained" else lost
genes = bundle.genes.set_index("gene").reindex(sorted(chosen))[["symbol", "chr", "start"]]
genes["in reference"] = genes.index.isin(list(reference))
genes["p baseline"] = bundle.run_scores(base)["p"].reindex(genes.index)
genes["p mapping"] = bundle.run_scores(pick)["p"].reindex(genes.index)
if only_ref:
    genes = genes[genes["in reference"]]
genes = genes.reset_index().sort_values(["in reference", "p mapping" if side == "gained" else "p baseline"],
                                        ascending=[False, True])
st.caption(f"{len(genes):,} genes {side} by {mapping_of[pick]} against {mapping_of[base]}. "
           "Click a gene to open it in Gene lookup, with the locus plot of the SNPs each mapping assigns to it.")
event = st.dataframe(link_style(genes), hide_index=True, width="stretch", height=min(420, 38 + 35 * len(genes)),
                     key=f"ref_tbl_{pick}_{side}", on_select="rerun", selection_mode="single-cell",
                     column_config={"p baseline": st.column_config.NumberColumn(format="%.2e"),
                                    "p mapping": st.column_config.NumberColumn(format="%.2e"),
                                    "in reference": st.column_config.CheckboxColumn()})
for row, col in event.selection.cells:
    if col in ("symbol", "gene"):
        st.session_state["gene_q"] = genes.iloc[row]["gene"]
        st.switch_page("views/gene_lookup.py")
