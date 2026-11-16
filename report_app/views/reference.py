from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots, reference as reference_module
from gwasreport.chart import chart
from gwasreport import order as ordering
from gwasreport.labels import (EXTENSION, NOTHING, colour_on, full_name, link_style, mapping_grid,
                               mapping_styles)
from gwasreport.reference import (LIST_SUFFIXES, chance_band, configured_lists, coverage, gained_lost, match,
                                  match_weights, read_table, read_weights, summary, tokens)
from gwasreport.theme import color_map

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]

st.title("Reference comparison")
st.caption("Check mappings and methods against genes the literature already links to the trait. The overview "
           "compares every method on every mapping, across GWAS. Below, for one GWAS and method, each mapping is "
           "measured against a *mapping baseline* (the genes it calls significant and that mapping does not are "
           "*gained*) or on its own. Either way, what counts is finding more reference genes than chance would "
           "give. *Mapping baseline* means a mapping to compare with, not the baseline scoring methods.")


def _use(name, names, weights=None):
    st.session_state["ref_genes"] = (name, names)
    st.session_state["ref_weights"] = weights or {}


def _from_upload():
    up = st.session_state.get("ref_upload")
    if up is not None:
        data = up.getvalue()
        _use(up.name, read_table(data), read_weights(data))


def _from_paste():
    if st.session_state.get("ref_paste", "").strip():
        _use("pasted list", tokens(st.session_state["ref_paste"]))


def _from_preset(presets):
    name = st.session_state.get("ref_preset")
    if name in presets:
        data = presets[name].read_bytes()
        _use(name, read_table(data), read_weights(data))


def _clear():
    st.session_state["ref_genes"] = None  # None, not absent: a preset is not loaded again by itself


def load_list():
    """The reference list in use. Lists given at start (`--reference`) are offered first and the first one is
    loaded; picking another one, uploading or pasting replaces it. It survives a visit to another page"""
    presets = configured_lists()
    if "ref_genes" not in st.session_state and presets:
        st.session_state["ref_preset"] = next(iter(presets))
        _from_preset(presets)
    elif st.session_state.get("ref_genes") and not st.session_state.get("_ref_weight_loader_updated"):
        loaded_name = st.session_state["ref_genes"][0]
        upload = st.session_state.get("ref_upload")
        if upload is not None and upload.name == loaded_name:
            _from_upload()
        elif loaded_name in presets:
            data = presets[loaded_name].read_bytes()
            _use(loaded_name, read_table(data), read_weights(data))
        st.session_state["_ref_weight_loader_updated"] = True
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
weights = st.session_state.get("ref_weights", {})
reference_weights = match_weights(weights, bundle.genes)
msg = f"**{name}**: {len(reference):,} genes matched"
if missing:
    msg += f", {len(missing):,} names not found in the gene annotation"
st.markdown(msg + ".")
if missing:
    with st.expander("Names not found"):
        st.write(", ".join(missing[:500]) + (" …" if len(missing) > 500 else ""))
if not reference:
    st.stop()

colored = colour_on()
code_version = Path(reference_module.__file__).stat().st_mtime
coding = bool(st.session_state.get("coding_only"))


@st.cache_data(show_spinner="Counting reference genes…", max_entries=8)
def coverage_table(_bundle, revision, run_ids, sig, reference, coding, code_version):
    return coverage(_bundle, run_ids, sig, set(reference))


st.subheader("Reference gene coverage", anchor=False)
all_runs = bundle.runs
all_gwas = ordering.gwas(bundle, all_runs["gwas"])
all_methods = ordering.methods(all_runs["method_label"])
c1, c2 = st.columns(2, vertical_alignment="bottom")
ov_gwas = c1.multiselect("GWAS", all_gwas, default=all_gwas, key="ref_ov_gwas",
                         help="One panel per GWAS. A reference list belongs to one trait: drop the GWAS of other "
                              "traits.")
ov_methods = c2.multiselect("Methods", all_methods, default=all_methods, key="ref_ov_methods")
FEW = 5  # runs with fewer significant genes are drawn pale where the measure is a ratio of them
# (tab, column, name in the order options, axis title, unit, chance line, fade, one sentence on what it means)
MEASURES = [
    ("Enrichment", "enrichment", "enrichment", "Reference genes among the significant genes, × chance", "×", True,
     FEW, "**Enrichment**: how many times more reference genes are among a run's significant genes than chance "
          "would put there, given the genes it scored. 1× (dashed line) is no better than random, so a method "
          "that calls almost everything significant ends up near 1×."),
    ("Precision", "precision", "precision", "Significant genes that are reference genes", "%", False, FEW,
     "**Precision**: the share of a run's significant genes that are reference genes, i.e. how clean its hits "
     "are. It does not correct for how common reference genes are among the scored genes (Enrichment does)."),
    ("Coverage", "coverage", "coverage", "Matched reference genes significant", "%", False, 0,
     "**Coverage**: the share of the matched reference genes a run calls significant, i.e. how much of the list "
     "it finds. A method that calls more genes significant finds more by sheer number."),
]
ov_runs = all_runs[all_runs["gwas"].isin(ov_gwas) & all_runs["method_label"].isin(ov_methods)]
if ov_runs.empty:
    st.info("Pick at least one GWAS and one method.")
else:
    cov = coverage_table(bundle, bundle.revision, tuple(ov_runs["run_id"]), sig, frozenset(reference), coding, code_version)
    cov = cov.merge(ov_runs[["run_id", "gwas", "method_label", "mapping_label"]], on="run_id")
    cov["coverage"] = 100 * cov["in_ref"] / len(reference)
    cov["precision"] = 100 * cov["in_ref"] / cov["significant"].where(cov["significant"] > 0)
    shown_methods = [m for m in all_methods if m in set(cov["method_label"])]
    panels = [g for g in all_gwas if g in set(cov["gwas"])]
    clicks = []
    for tab, (_, col, word, axis_title, unit, chance, fade, meaning) in zip(st.tabs([m[0] for m in MEASURES]), MEASURES):
        with tab:
            st.markdown(meaning)
            mean_all = f"Mean {word} (all points shown)"
            metrics = {mean_all: cov.groupby("mapping_label")[col].mean().to_dict(),
                       **{f"Mean {word} · {m}": d.groupby("mapping_label")[col].mean().to_dict()
                          for m, d in cov.groupby("method_label")}}
            picked_order = ordering.order_choice(
                st, f"ref_ov_order_{col}", list(metrics),
                help=f"Global: the sidebar's order. Otherwise by {word}, highest first: on average over the shown "
                     "points, or of one method (mean over the GWAS shown).")
            order = ordering.apply_order(picked_order, ordering.sort_labels(bundle, cov["mapping_label"].unique()),
                                         metrics)
            if colored:
                # The legend stands left of the row labels: a narrow column, one line per setting where possible
                names, ov_legend, _ = mapping_grid({m: m for m in order}, positional_ink=True, legend_width=40)
            else:
                names, ov_legend = {m: m for m in order}, ""
            dots = cov.assign(method=cov["method_label"], row=cov["mapping_label"].map(names),
                              k=cov["in_ref"], n=cov["significant"],
                              name=[full_name([], m, []) for m in cov["mapping_label"]])
            fig = plots.coverage_dots(dots, [names[m] for m in order], panels, shown_methods,
                                      color_map(shown_methods, all_methods),
                                      f"Reference gene {word} · {sig.describe()}", len(reference), value=col,
                                      axis_title=axis_title, unit=unit, chance_line=chance, fade_below=fade)
            event = chart(st, fig, legend=ov_legend, legend_left=True, width="stretch", key=f"ref_ov_dots_{col}",
                          on_select="rerun", selection_mode="points")
            clicks.append((col, [p["customdata"] for p in (event.selection.points if event and event.selection else [])
                                 if p.get("customdata")]))
    st.caption("One row per mapping, one marker per method, one panel per GWAS; the grey bar runs from the lowest "
               "to the highest method. Reference genes a method did not score count against its coverage. "
               f"Pale markers: fewer than {FEW} significant genes, so the ratio is noisy. The hover gives all three "
               "measures. Click a point to open that GWAS and method below.")
    for col, picked in clicks:  # a click that is new in any of the tabs
        point = tuple(picked[0][4:6]) if picked else None
        if point and point != st.session_state.get(f"_ref_ov_clicked_{col}"):
            st.session_state["ref_gwas"], st.session_state["ref_method"] = point
        st.session_state[f"_ref_ov_clicked_{col}"] = point

# A mapping baseline only makes sense within one GWAS, and runs are only comparable with the same method
st.subheader("One GWAS and method", anchor=False)
runs = bundle.runs
c1, c2 = st.columns(2)
gwas = c1.selectbox("GWAS", ordering.gwas(bundle, runs["gwas"]), key="ref_gwas")
methods = ordering.methods(runs.loc[runs["gwas"] == gwas, "method_label"])
if st.session_state.get("ref_method") not in methods:
    st.session_state.pop("ref_method", None)
method = c2.selectbox("Method", methods, key="ref_method")
runs = runs[(runs["gwas"] == gwas) & (runs["method_label"] == method)].copy()
runs = ordering.sort_runs(bundle, runs, ("mapping",))
mapping_of = dict(zip(runs["run_id"], runs["mapping_label"]))
# Default mapping baseline: the positional-only mapping with the smallest window (U0D0 when there is one)
pos_only = runs[runs["mapping_type"].str.lower() == "positional"]
window = pd.to_numeric(pos_only["pos_up"], errors="coerce").fillna(0) + pd.to_numeric(pos_only["pos_down"], errors="coerce").fillna(0)
default = pos_only.loc[window.sort_values(kind="stable").index[0], "run_id"] if len(pos_only) else runs["run_id"].iloc[0]
if st.session_state.get("ref_base") not in mapping_of:  # first visit, or another GWAS / method
    st.session_state["ref_base"] = default

varying = {d: lbl for d, lbl in bundle.dims.items() if d not in ("gwas", "method_label") and runs[d].nunique() > 1}
labels = list(varying.values())
c1, c2 = st.columns(2)
colour_options = [NOTHING, *labels]
if st.session_state.get("ref_colour") not in colour_options:
    st.session_state["ref_colour"] = "Mapping type" if "Mapping type" in colour_options else NOTHING
colour_by = c1.selectbox("Colour by", colour_options, key="ref_colour")
shape_options = [EXTENSION, NOTHING, *labels]
if st.session_state.get("ref_shape") not in shape_options:
    st.session_state["ref_shape"] = EXTENSION
shape_by = c2.selectbox("Shape by", shape_options, key="ref_shape",
                        help="Extension data: one shape per eQTL / Hi-C / TOM setting.")

without_baseline, with_baseline = st.tabs(["Mapping comparison", "Against a mapping baseline"])
with with_baseline:
    base = st.selectbox("Mapping baseline", list(runs["run_id"]), format_func=mapping_of.get, key="ref_base",
                        help="The mapping the others are measured against, usually the plain positional one. "
                             "Not the baseline scoring methods.")
if len(runs) < 2:
    st.info("This GWAS and method have only one mapping, so there is nothing to compare.")
    st.stop()



@st.cache_data(show_spinner="Comparing with the reference…", max_entries=8)
def table(_bundle, revision, run_ids, base, sig, reference, coding, code_version):
    return summary(_bundle, _bundle.runs.set_index("run_id", drop=False).loc[list(run_ids)], base, sig,
                   set(reference))


res = table(bundle, bundle.revision, tuple(runs["run_id"]), base, sig, frozenset(reference),
            bool(st.session_state.get("coding_only")), Path(reference_module.__file__).stat().st_mtime)
res["mapping"] = res["run_id"].map(mapping_of)

@st.cache_data(max_entries=16)
def band(total, hits, max_draws):
    return chance_band(total, hits, max_draws)


meta = runs.set_index("run_id")
hexes, symbols, _, _, colour_legend, shape_legend = mapping_styles(meta.loc[res["run_id"]].reset_index(), varying,
                                                                   colour_by, shape_by)
res = res.assign(name=[full_name([], m, []) for m in res["mapping"]], hex=hexes, symbol=symbols)
legends = (colour_legend, shape_legend, colour_by, shape_by)


def view(prefix, n_col, total_col, hits_col, rows):
    """The rows' columns for one view under the names the plot takes; sorted by reference genes beyond chance"""
    out = rows.assign(n=rows[n_col], k=rows[f"{prefix}_in_ref"], expected=rows[f"{prefix}_expected"],
                      enrichment=rows[f"{prefix}_enrichment"], p=rows[f"{prefix}_p"])
    # One band fits every point only when all share the gene pool; else it is the median pool's, as a guide
    total, hits = int(out[total_col].median()), int(out[hits_col].median())
    shared = out[total_col].nunique() == 1 and out[hits_col].nunique() == 1
    b = band(total, hits, min(total, max(10, int(out["n"].max() * 1.08))))
    b = (*b, "range of chance (90 %)" if shared else "range of chance (90 %, median gene pool)")
    return out.assign(_excess=out["k"] - out["expected"]).sort_values("_excess", ascending=False), b


def small_table(df, n_label, n_help, pool_help, lost=False):
    """Counts, reference coverage, enrichment and the chance test, with one line per column below; with
    `lost` also the lost genes and the net change of the reference coverage"""
    total = len(reference)
    if lost:
        df = df.assign(coverage=100 * (df["k"] - df["lost_in_ref"]) / total)
        columns = {
            "n": (st.column_config.NumberColumn("gained genes"),
                  "genes significant in this mapping but not in the mapping baseline."),
            "lost": (st.column_config.NumberColumn("lost genes"),
                     "genes significant in the mapping baseline but not in this mapping."),
            "k": (st.column_config.NumberColumn("gained in reference"), "gained genes that are reference genes."),
            "lost_in_ref": (st.column_config.NumberColumn("lost in reference"), "lost genes that are reference genes."),
            "coverage": (st.column_config.NumberColumn("Δ reference coverage (%)", format="%+.1f%%"),
                         f"(gained − lost reference genes) / all {total:,} matched reference genes; negative when "
                         "more are lost. It grows with every added gene, chance included."),
            "expected": (st.column_config.NumberColumn("expected gain", format="%.1f"),
                         f"reference genes chance would put among that many gained genes, drawn from {pool_help}."),
            "enrichment": (st.column_config.NumberColumn("enrichment", format="%.1f×"),
                           "gained in reference / expected gain: 1× = chance, so adding random genes does not "
                           "raise it. Unstable with few gained genes."),
            "p": (st.column_config.NumberColumn("p", format="%.1e"),
                  "one-sided hypergeometric test that the gained genes hold more reference genes than chance; "
                  "not corrected for the number of mappings."),
        }
    else:
        df = df.assign(coverage=100 * df["k"] / total)
        columns = {
            "n": (st.column_config.NumberColumn(n_label), f"{n_help[0].lower()}{n_help[1:]}"),
            "k": (st.column_config.NumberColumn(f"{n_label} in reference"),
                  f"{n_label} genes that are reference genes."),
            "coverage": (st.column_config.NumberColumn("reference coverage (%)", format="%.1f%%"),
                         f"{n_label} reference genes / all {total:,} matched reference genes, including those this "
                         "run did not score."),
            "expected": (st.column_config.NumberColumn("expected", format="%.1f"),
                         f"reference genes chance would put among that many genes, drawn from {pool_help}."),
            "enrichment": (st.column_config.NumberColumn("enrichment", format="%.1f×"),
                           f"{n_label} in reference / expected: 1× = chance. Unstable with few genes."),
            "p": (st.column_config.NumberColumn("p", format="%.1e"),
                  "one-sided hypergeometric test that these genes hold more reference genes than chance; not "
                  "corrected for the number of mappings."),
        }
    config = {"mapping": "mapping", **{c: col for c, (col, _) in columns.items()}}
    st.dataframe(df[["mapping", *columns]], hide_index=True, width="stretch", column_config=config)
    st.caption("  \n".join(f"**{col['label']}**: {text}" for col, text in columns.values()))


with with_baseline:
    st.subheader(f"Against the mapping baseline {mapping_of[base]}", anchor=False)
    gain, b = view("gained", "gained", "open", "ref_open", res[res["run_id"] != base])
    event = chart(st, plots.reference_scatter(gain, b, f"Gained against {mapping_of[base]} · {method} · {sig.describe()}",
                                              "Genes significant in this mapping but not in the mapping baseline",
                                              "gained", *legends),
                  width="stretch", key="ref_scatter", on_select="rerun", selection_mode="points")
    clicked = [p["customdata"][0] for p in (event.selection.points if event and event.selection else [])
               if p.get("customdata")]
    if clicked and clicked[0] != st.session_state.get("_ref_clicked"):
        st.session_state["ref_pick"] = st.session_state["_ref_clicked"] = clicked[0]
    st.caption("Every point is one mapping. **Right** = it calls more genes significant that the mapping baseline does not; "
               "**up** = more of those new genes are reference genes. The grey band is where chance puts a point (90 % "
               "of random gene sets of that size; dashed line = its middle), so a mapping that simply calls more genes "
               "moves right *along* the band. Larger points have an exact one-sided p < 0.05. "
               "Counted on the genes both runs scored that the mapping baseline does not call significant, since only those "
               "can be gained. Click a point to list its genes at the bottom.")
    small_table(gain, "gained", "Significant here, not in the mapping baseline.",
                "the genes both runs scored that the mapping baseline does not call significant", lost=True)

    st.subheader("Gene gain / loss against the mapping baseline", anchor=False)
    c1, c2, c3 = st.columns([3, 1, 1])
    # By default the mapping that gains the most reference genes beyond chance
    if st.session_state.get("ref_pick") not in set(gain["run_id"]):
        st.session_state["ref_pick"] = gain["run_id"].iloc[0]
    pick = c1.selectbox("Mapping", gain["run_id"].tolist(), format_func=mapping_of.get, key="ref_pick")
    side = c2.radio("Genes", ["gained", "lost"], horizontal=True, key="ref_side")
    only_ref = c3.toggle("Reference genes only", value=True, key="ref_only")
    gained, lost, _, _ = gained_lost(bundle, base, pick, sig, reference)
    chosen = gained if side == "gained" else lost
    genes = bundle.genes.set_index("gene").reindex(sorted(chosen))[["symbol"]]
    genes["in reference"] = genes.index.isin(list(reference))
    if weights:
        genes["reference weight"] = genes.index.map(reference_weights)
    genes["p baseline"] = bundle.run_scores(base)["p"].reindex(genes.index)
    genes["p mapping"] = bundle.run_scores(pick)["p"].reindex(genes.index)
    genes["p change"] = (genes["p baseline"] - genes["p mapping"] if side == "gained"
                         else genes["p mapping"] - genes["p baseline"])
    if only_ref:
        genes = genes[genes["in reference"]]
    genes = genes.reset_index().sort_values(["in reference", "p mapping" if side == "gained" else "p baseline"],
                                            ascending=[False, True])
    shown_gained = gained & reference if only_ref else gained
    shown_lost = lost & reference if only_ref else lost
    qualifier = " reference" if only_ref else ""
    st.caption(f"**{len(shown_gained):,}{qualifier} genes gained** and **{len(shown_lost):,}{qualifier} genes lost** "
               f"by {mapping_of[pick]} against {mapping_of[base]}. Click a gene to open it in Gene lookup, "
               "with the track plot of the SNPs each mapping assigns to it.")
    event = st.dataframe(link_style(genes), hide_index=True, width="stretch", height=min(420, 38 + 35 * len(genes)),
                         key=f"ref_tbl_{pick}_{side}", on_select="rerun", selection_mode="single-cell",
                         column_config={"p baseline": st.column_config.NumberColumn(f"p {mapping_of[base]} mapping", format="%.2e", help="Gene p-value from the mapping baseline selected above."),
                                        "p mapping": st.column_config.NumberColumn(f"p {mapping_of[pick]} mapping", format="%.2e"),
                                        "p change": st.column_config.NumberColumn(
                                            "Gain" if side == "gained" else "Loss", format="%.2e",
                                            help=("Mapping-baseline p-value minus mapping p-value." if side == "gained"
                                                  else "Mapping p-value minus mapping-baseline p-value.")),
                                        "in reference": st.column_config.CheckboxColumn()})
    for row, col in event.selection.cells:
        if col in ("symbol", "gene"):
            st.session_state["gene_q"] = genes.iloc[row]["gene"]
            st.session_state["lookup_gwas"] = gwas
            st.switch_page("views/gene_lookup.py")

with without_baseline:
    st.subheader("Mapping comparison", anchor=False)
    alone, b = view("sig", "significant", "scored", "ref_scored", res)
    chart(st, plots.reference_scatter(alone, b, f"All significant genes · {method} · {sig.describe()}",
                                      "Significant genes", "significant", *legends), width="stretch")
    st.caption("The same for every mapping on its own, the mapping baseline included: all genes it calls significant, and "
               "how many of them are reference genes, against chance among all genes it scored. Literature lists often "
               "come from earlier GWAS with positional mapping, which favours positional mappings here; the gained "
               "genes in the *Against a mapping baseline* tab are the fairer test of what an extension adds.")
    small_table(alone, "significant", "Genes the run calls significant.", "all genes it scored")
