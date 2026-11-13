import re
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.filters import cascade_multi
from gwasreport import order as ordering
from gwasreport.labels import (EXTENSION, MAPPING_DIMS, NOTHING, SOURCE_TAG, colour_on, full_name,
                               grid_labels, mapping_styles, plain, source_parts, style_mapping, link_style,
                               variant_colours, variant_legend)
from gwasreport.theme import palette
from gwasreport.stats import (gene_sets, intersections, jaccard_matrix, significant, spearman,
                              topk_overlap, zstat_table)

bundle = st.session_state["bundle"]
sig, common_only = st.session_state["significance"]
dims = bundle.varying_dims

st.title("Compare")
st.caption("Narrow the runs down with the filters; every run left becomes one gene set: the genes it calls "
           "significant under the sidebar rule. A filter with several values selected lets that setting differ between the sets.")

if not dims:
    st.info("All runs share the same settings, so there is nothing to compare.")
    st.stop()

colored = colour_on()
RECOMMENDED = 8  # the colour palette has 8 hues; beyond that, lines and bars share colours

with st.expander("Filters", expanded=True):
    runs, empty = cascade_multi(bundle.runs, dims, "cmp")
    if empty:
        st.warning("Select at least one value for: " + ", ".join(empty) + ".")
    n_pick = 0 if empty else len(runs)
    colour = "orange" if n_pick > RECOMMENDED else "green"
    pick_ids = () if empty else tuple(runs["run_id"])
    with st.container(horizontal=True, vertical_alignment="center"):
        if st.button("Confirm selection", type="primary", disabled=n_pick < 2,
                     help="Needs at least 2 runs." if n_pick < 2 else None):
            st.session_state["cmp_confirmed"] = pick_ids
        st.markdown(f"**:{colour}[{n_pick} runs]** would be compared. Recommended: at most {RECOMMENDED} "
                    "(more are fine, but get slow and hard to read).")

confirmed = st.session_state.get("cmp_confirmed")
if not confirmed:
    st.info("Choose the runs with the filters, then press **Confirm selection** to draw the plots.")
    st.stop()
if set(confirmed) != set(pick_ids):
    st.warning("The filters changed since the plots were made. Press **Confirm selection** to update them.")

runs = bundle.runs[bundle.runs["run_id"].isin(confirmed)].copy()
varying = [d for d in dims if runs[d].nunique() > 1]
# A set is named by what differs between the sets: the mapping (as its full name, parts coloured by
# source) when any mapping setting varies, plus GWAS and/or method when those vary.
with_mapping = any(d in MAPPING_DIMS for d in varying)
others = [d for d in varying if d not in MAPPING_DIMS]
# The method always comes first, then the mapping, then whatever else differs (the GWAS).
lead_dims = [d for d in others if d == "method_label"]
rest_dims = [d for d in others if d != "method_label"]
# With colours on, a plot label only names the source ("eQTL", "Hi-C") and the colour says which eQTL / Hi-C /
# TOM setting it is; the legend above the plots spells that out. The labels line up as a grid: one column per
# part, so a set without eQTL leaves that column empty. Labels must stay unique per run (they key the
# plots' data), so labels that still collide get invisible zero-width spaces.
colours = variant_colours(runs["mapping_label"]) if colored and with_mapping else {}
shown = lambda row, dim_list: [str(row[d]) for d in dim_list if str(row[d]) not in ("n/a", "none")]
plain_names, html_names, name_parts, full = [], [], {}, []
grid = []
for _, row in runs.iterrows():
    lead, rest = shown(row, lead_dims), shown(row, rest_dims)
    plain = " · ".join(lead + ([row["mapping_label"]] if with_mapping else []) + rest)
    plain_names.append(plain)
    name_parts[plain] = (lead, row["mapping_label"], rest)
    full.append(full_name(lead, row["mapping_label"], rest))
    if colours:
        pos = re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", row["mapping_label"])[0]
        src = source_parts(row["mapping_label"])
        grid.append([(t, None) for t in lead] + [(pos, None)]
                    + [(SOURCE_TAG[k], colours[(k, src[k])]) if k in src else ("", None)
                       for k in SOURCE_TAG if any(k in source_parts(m) for m in runs["mapping_label"])]
                    + [(t, None) for t in rest])
    else:
        mapping_html = style_mapping(row["mapping_label"], colored)
        html_names.append(" · ".join(lead + ([mapping_html] if with_mapping else []) + rest))
if colours:
    html_names = grid_labels(grid)
seen = {}
for i, name in enumerate(html_names):
    seen[name] = seen.get(name, -1) + 1
    html_names[i] = name + "\u200b" * seen[name]
# What every plot gets: the colour legend above it, and the full description of a set in its tooltips.
clean = dict(zip(plain_names, full))  # readable one-line name of each set, for selectors and axis titles
legend = variant_legend(colours) if colours else ""
full_of = dict(zip(html_names, full)) if colours else None
runs["set_plain"], runs["set_label"] = plain_names, html_names
# Order: per method (fixed method order), then GWAS (samplesheet order), then the sidebar's global mapping order.
runs = ordering.sort_runs(bundle, runs, ("method", "gwas", "mapping"))

if len(runs) < 2:
    st.warning(f"Only {len(runs)} run matches. Select more values in the filters.")
    st.stop()
varying_labels = [dims[d] for d in varying]
if varying:
    st.caption("The sets differ in: " + ", ".join(varying_labels) + ".")

all_labels = list(runs["set_plain"])
html_of = dict(zip(runs["set_plain"], runs["set_label"]))  # plots take the coloured names
picked = all_labels  # the filters above are the only selection: every run left is a set
st.caption(f"{len(picked)} sets. With more than 8, colours in the line charts repeat.")



def cchart(container, fig, **kwargs):
    return chart(container, fig, legend=legend, hover=full_of, **kwargs)


@st.cache_data(show_spinner="Computing set statistics…", max_entries=6)
def set_stats(_bundle, run_ids, sig, common_only, coding):
    """Gene sets, Z table and the two similarity matrices of these runs, keyed by run id."""
    sub = _bundle.runs.set_index("run_id", drop=False).loc[list(run_ids)].copy()
    sub["set_label"] = sub["run_id"]
    sets = gene_sets(_bundle, sub, sig, common_only)
    wide = zstat_table(_bundle, sub, common_only)
    return sets, wide, jaccard_matrix(sets), spearman(wide)


_by_run = dict(zip(runs["run_id"], runs["set_label"]))
sets, wide, jac, rho = set_stats(bundle, tuple(runs["run_id"]), sig, common_only,
                                 bool(st.session_state.get("coding_only")))
sets = {_by_run[k]: v for k, v in sets.items()}
wide = wide.rename(columns=_by_run)
jac = jac.rename(index=_by_run, columns=_by_run)
rho = rho.rename(index=_by_run, columns=_by_run)
sizes = {k: len(v) for k, v in sets.items()}
bar_order = ordering.plot_order(st, "cmp_bar_order", list(sizes), metrics={"Significant genes": sizes})
cchart(st, plots.counts_bar(bar_order, [sizes[k] for k in bar_order],
                                 f"Significant genes per set ({sig.describe()})"),
                width="stretch")

# A click on a similarity cell sends the user to the Z scatter tab with that pair; the tab and the two axis
# selectors are set here, before they exist in this run (a widget's state cannot change after that).
if "cmp_zx" not in st.session_state or st.session_state["cmp_zx"] not in picked:
    st.session_state["cmp_zx"], st.session_state["cmp_zy"] = picked[0], picked[1]
goto = st.session_state.pop("_cmp_goto", None)
if goto:
    st.session_state["cmp_zx"], st.session_state["cmp_zy"] = goto
    st.session_state["cmp_tab"] = "Z scatter"
tab_table, tab_upset, tab_sim, tab_zdist, tab_scatter, tab_topk, tab_cov = st.tabs(
    ["Gene table (p-values)", "Overlap (UpSet)", "Similarity", "Z distributions", "Z scatter",
     "Top-k agreement", "Coverage"], key="cmp_tab", on_change="rerun")


SOURCE_SHORT = {"EQTL": "eQTL", "HIC": "Hi-C", "TOM": "TOM"}


def _short(name, expand=()):
    """Compact column header: the method, the positional window, then one word per further source in use.

    'MAGMA · U0D0 EQTL Brain Cortex HIC U0D0 Liver' -> 'MAGMA · U0D0 · eQTL · Hi-C'. The table cannot wrap
    headers, so tissues and parameters stay in the tooltip (the full name). Sources in `expand` keep their
    detail ('eQTL Brain Cortex'), used where two sets would otherwise get the same header.
    """
    lead, mapping, rest = name_parts[name]
    parts = re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", mapping)
    segs = _segments(name)
    short = [parts[0].split(" ", 1)[0]] + [segs[k] if k in expand else SOURCE_SHORT[k]
                                           for k in (p.split(" ", 1)[0] for p in parts[1:])]
    return " · ".join(lead + (short if with_mapping else []) + rest)


def _segments(name):
    """{'EQTL': 'eQTL Brain Cortex', ...}: the mapping's source parts, by source."""
    return {key: f"{SOURCE_SHORT[key]} {detail}" for key, detail in source_parts(name_parts[name][1]).items()}


# Column headers per set. Sets that shorten to the same text (e.g. two eQTL tissues) show the part that
# differs in their header ('U0D0 · eQTL Brain Cortex'); a table header is a single plain line, so there is
# no colour or wrapping to use. Zero-width spaces only guard against any remaining identical headers.
shorts = {n: _short(n) for n in runs["set_plain"]}
headers = {}
for short in dict.fromkeys(shorts.values()):
    group = [n for n, sh in shorts.items() if sh == short]
    differing = ()
    if len(group) > 1:
        segs = {n: _segments(n) for n in group}
        differing = tuple(k for k in SOURCE_SHORT if len({segs[n].get(k) for n in group}) > 1)
    used = {}
    for n in group:
        h = _short(n, differing)
        used[h] = used.get(h, -1) + 1
        headers[n] = h + "\u200b" * used[h]


def _px(chars):
    """Pixel width for a column that must show `chars` characters plus the header's menu/sort icon."""
    return int(chars * 6.3) + 40


def p_columns(table):
    """Column settings: each column exactly as wide as its title (or its longest cell, if wider), so the
    header never gets cut; the table scrolls sideways when that adds up to more than the page. The full
    set name is the p column's tooltip."""
    full = {h: n for n, h in headers.items()}
    config = {}
    for c in table.columns:
        if c in full:
            config[c] = st.column_config.NumberColumn(format="%.2e", width=_px(len(c)), help=full[c])
        elif c == DIFF:
            config[c] = st.column_config.NumberColumn(
                format="%+.2f", width=_px(8),
                help=f"Z in {clean[diff_pair[1]]} minus Z in {clean[diff_pair[0]]}: positive = stronger in "
                     "the run with more extensions. Empty when a run did not score the gene.")
        else:
            cells = table[c].astype(str).str.len().max() if len(table) else 0
            config[c] = st.column_config.Column(width=_px(max(len(c), cells)))
    return config


def gene_table(table, key):
    """Gene table whose symbol / ID cells open the gene in Gene lookup when clicked."""
    flat = table.reset_index()
    flat = flat[["symbol", "gene", *[c for c in flat.columns if c not in ("symbol", "gene")]]]
    shown = link_style(flat)
    st.caption("Click a gene symbol or ID to open it in Gene lookup.")
    event = st.dataframe(shown, hide_index=True, width="stretch", key=key, on_select="rerun",
                         selection_mode="single-cell", column_config=p_columns(flat))
    for row, col in event.selection.cells:
        if col in ("symbol", "gene"):
            open_gene(flat.iloc[row]["gene"])


def open_gene(gene):
    """Gene lookup on `gene` in the first run of the table (column order) that scored it."""
    st.session_state["gene_q"] = gene
    st.session_state["lookup_match"] = gene
    for run in runs["run_id"]:
        if pd.notna(bundle.run_scores(run)["p"].get(gene)):
            r = runs.loc[runs["run_id"] == run].iloc[0]
            st.session_state["lookup_gwas"] = r["gwas"]
            st.session_state["lookup_track_method"] = r["method_label"]
            st.session_state["lookup_track_mapping"] = str(r["mapping_id"])
            break
    st.switch_page("views/gene_lookup.py")


# With exactly two runs the tables get their Z difference, to find the genes the change between the two runs moves
# most: always Z of the run with more extensions minus Z of the one with fewer (then larger minus smaller window,
# then later minus earlier in the global order), so the sign does not depend on the order chosen.
# On Z, not p: p near 0 has no usable scale (see REPORT.md, Z vs p).
DIFF = "ΔZ"
diff_runs = ordering.more_extended(bundle, runs.iloc[0], runs.iloc[1]) if len(runs) == 2 else None
diff_pair = [r["set_plain"] for r in diff_runs] if diff_runs else None


def gene_frame(genes):
    cols = {}
    for _, row in runs.iterrows():
        sc = bundle.run_scores(row["run_id"])
        cols[headers[row["set_plain"]]] = sc["p"].reindex(genes)
    df = pd.DataFrame(cols, index=pd.Index(genes, name="gene"))
    df.insert(0, "symbol", bundle.symbol.reindex(genes).fillna(pd.Series(genes, index=genes)).to_numpy())
    if diff_pair:
        z = [bundle.run_scores(r["run_id"])["zstat"].reindex(genes) for r in diff_runs]
        df[DIFF] = (z[1] - z[0]).to_numpy()
    return df


with tab_upset:
    c1, c2 = st.columns(2)
    max_bars = c1.slider("Maximum bars", 5, 60, 30)
    sort_by = c2.radio("Sort by", ["size", "degree"], horizontal=True,
                       format_func={"size": "size", "degree": "number of sets"}.get,
                       help="Size: largest intersections first. Number of sets: genes in one set only first, "
                            "then those shared by two, and so on.")
    inter, names = intersections(sets, min_size=1, max_bars=max_bars, sort_by=sort_by)
    if inter.empty:
        st.info("No significant genes in the selected sets under the current rule.")
    else:
        event = cchart(st, plots.upset(inter, names, sizes, hover=full_of), key="upset", width="content",
                                on_select="rerun", selection_mode="points")
        chosen_idx = sorted({int(np.ravel(p["customdata"])[0]) for p in event.selection.points
                             if p.get("customdata") is not None}) if event and event.selection else []
        if not chosen_idx:
            st.caption("Click a bar or matrix column to list its genes.")
        else:
            genes = sorted({g for i in chosen_idx for g in inter.loc[i, "genes"]})
            st.subheader(f"{len(genes)} genes in the selected intersection(s) (p-values)")
            table = gene_frame(genes)
            gene_table(table, "cmp_tbl_intersection")
            st.download_button("Download CSV", table.to_csv().encode(), "intersection_genes.csv",
                               "text/csv")

def z_scatter_section(a, b, key):
    """The Z scatter of two sets (given by plain name): points open their gene in Gene lookup."""
    run_a = runs.loc[runs["set_plain"] == a, "run_id"].iloc[0]
    run_b = runs.loc[runs["set_plain"] == b, "run_id"].iloc[0]
    # readable, black names here (no colour tags): the axis titles and legend entries name the sets
    a, b = clean[a], clean[b]
    df = pd.DataFrame({a: bundle.run_scores(run_a)["zstat"],
                       b: bundle.run_scores(run_b)["zstat"]}).dropna()
    df["symbol"] = bundle.symbol.reindex(df.index).fillna(pd.Series(df.index, index=df.index))
    sig_a = significant(bundle, run_a, sig).reindex(df.index, fill_value=False).to_numpy()
    sig_b = significant(bundle, run_b, sig).reindex(df.index, fill_value=False).to_numpy()
    r = df[[a, b]].rank().corr().iloc[0, 1] if len(df) > 2 else np.nan
    event = chart(st, plots.z_scatter(df, a, b, sig_a, sig_b, r), key=key, width="stretch",
                  on_select="rerun", selection_mode="points")
    st.caption(f"{len(df)} genes scored in both runs. Click a point to open that gene in Gene lookup.")
    points = event.selection.points if event and event.selection else []
    if points and points[0].get("customdata") is not None:
        st.session_state["gene_q"] = points[0]["customdata"][1]
        st.session_state["lookup_gwas"] = bundle.runs.loc[bundle.runs["run_id"] == run_a, "gwas"].iloc[0]
        st.switch_page("views/gene_lookup.py")


with tab_sim:
    sim_order = ordering.plot_order(st, "cmp_sim_order", list(jac.index),
                                    clusters={"Jaccard": jac, "Spearman": rho},
                                    help="Both heatmaps use this order. Global: the sidebar's order. Clustering: "
                                         "sets with similar results next to each other.")
    jac, rho = (m.reindex(index=sim_order, columns=sim_order) for m in (jac, rho))
    # Square cells, as wide as the page allows: side by side while the matrices are small, one under the
    # other from 14 sets on (names and cells would get too small in half the width).
    slots = st.columns(2) if len(sets) < 14 else [st, st]
    plain_of = dict(zip(runs["set_label"], runs["set_plain"]))
    clicked = []
    for slot, key, fig in ((slots[0], "cmp_heat_jaccard",
                            plots.heatmap(jac, "Jaccard index of significant genes", colorbar_title="Jaccard",
                                          square=True, clickable=True)),
                           (slots[1], "cmp_heat_rho",
                            plots.heatmap(rho, "Spearman correlation of gene rankings", zmin=-1, zmax=1,
                                          diverging=True, colorbar_title="ρ", square=True, clickable=True))):
        event = cchart(slot, fig, key=key, width="stretch", on_select="rerun", selection_mode="points")
        pts = [p for p in (event.selection.points if event and event.selection else [])
               if p.get("customdata") is not None]
        pair = tuple(pts[0]["customdata"][:2]) if pts else None
        new = bool(pair) and pair != st.session_state.get(f"_prev_{key}")
        st.session_state[f"_prev_{key}"] = pair
        if new and pair[0] != pair[1] and max(pair) < len(runs):  # a cell off the diagonal, clicked just now
            st.session_state["_cmp_goto"] = (plain_of[jac.index[pair[0]]], plain_of[jac.columns[pair[1]]])
            st.rerun()
    st.caption("Correlations use the genes both runs scored"
               + (" (restricted to genes scored in every set)." if common_only else ".")
               + " Click a cell to open that pair in the Z scatter tab.")

with tab_zdist:
    box_order = ordering.plot_order(st, "cmp_zbox_order", list(wide.columns),
                                    metrics={"Median Z": wide.median().to_dict()})
    cchart(st, plots.z_box({c: wide[c].dropna() for c in box_order}), width="stretch")
    st.caption("Z statistics of every gene each run scored"
               + (", restricted to genes scored in every set." if common_only else ".")
               + " Shifts or wider spreads show systematic differences between the runs.")

with tab_scatter:
    c1, c2 = st.columns(2)
    a = c1.selectbox("x axis", picked, key="cmp_zx", format_func=clean.get)
    b = c2.selectbox("y axis", picked, key="cmp_zy", format_func=clean.get)
    if a == b:
        st.info("Pick two different sets.")
    else:
        z_scatter_section(a, b, "cmp_zscatter")

with tab_topk:
    ref = st.selectbox("Reference set", picked, key="cmp_topk_ref", format_func=clean.get)
    others = [s for s in picked if s != ref]
    ks = [10, 20, 50, 100, 200, 500, 1000, 2000]
    p_ref = bundle.run_scores(runs.loc[runs["set_plain"] == ref, "run_id"].iloc[0])["p"]
    curves = {html_of[s]: topk_overlap(p_ref, bundle.run_scores(runs.loc[runs["set_plain"] == s, "run_id"].iloc[0])["p"], ks)
              for s in others}
    cchart(st, plots.topk_lines(ks, curves, list(html_of.values()), clean[ref]), width="stretch")
    st.caption("For each k: the share of the reference's k best genes that are also among "
               "the other set's k best, counted over genes both runs scored.")

# Plotly's own legend click hides the entry; this script dims it to 50 % instead. See coverage_highlight.js.
HIGHLIGHT_JS = "<script>" + (Path(__file__).parent.parent / "gwasreport" / "coverage_highlight.js").read_text() + "</script>"


def series_dims_for(join_by):
    """Run columns that must match for two sets to share a line when joining by `join_by`."""
    skip = ("eqtl_tissue", "hic_file", "tom_expr") if join_by == EXTENSION \
        else tuple(d for d in varying if dims[d] == join_by)
    return ["run_id"] if join_by == NOTHING else [d for d in bundle.dims if d not in skip]


def n_lines(join_by):
    """How many lines the plot would draw: groups of at least two sets that match apart from `join_by`."""
    keys = pd.Series(["|".join(str(row[d]) for d in series_dims_for(join_by)) for _, row in runs.iterrows()])
    return int((keys.value_counts() > 1).sum())


with tab_cov:
    st.html(HIGHLIGHT_JS, unsafe_allow_javascript=True)
    c1, c2, c3 = st.columns(3)
    colour_options = [NOTHING, *varying_labels]
    colour_by = c1.selectbox("Colour by", colour_options, key="cmp_cov_colour",
                             index=colour_options.index("Mapping type") if "Mapping type" in colour_options else 0)
    shape_by = c2.selectbox("Shape by", [EXTENSION, NOTHING, *varying_labels], key="cmp_cov_shape",
                            help="Extension data: one shape per eQTL / Hi-C / TOM setting.")
    # The tissues of eQTL, Hi-C and TOM change together (one tissue per set), so they are joined as one
    # choice, "Extension data", not one source at a time.
    ext_dims = ("eqtl_tissue", "hic_file", "tom_expr")
    join_options = [o for o in [*[dims[d] for d in varying if d not in ext_dims], EXTENSION]
                    if n_lines(o)] + [NOTHING]  # only what draws at least one line with the current sets
    if st.session_state.get("cmp_cov_join") not in join_options:
        st.session_state.pop("cmp_cov_join", None)
    join_by = c3.selectbox("Connect sets that differ only in", join_options, key="cmp_cov_join",
                           index=join_options.index("Positional window") if "Positional window" in join_options
                           else 0,
                           help="Sets that are identical apart from this setting are joined by a line, in "
                                "order of coverage. Extension data: sets of the same mapping type whose "
                                "eQTL / Hi-C / TOM tissues differ (all tissues change together).")
    shade = st.toggle("Shade by positional window size", value=True, key="cmp_cov_shade",
                      help="Within each colour, a larger positional window is drawn darker.")
    hexes, symbols, colour_keys, shape_keys, colour_legend, shape_legend = mapping_styles(
        runs, {d: dims[d] for d in varying}, colour_by, shape_by, shade)
    # Sets that are identical apart from the chosen setting form one series (one line).
    series_dims = series_dims_for(join_by)
    cov = pd.DataFrame({
        "label": runs["set_label"].to_numpy(),
        "full": [clean[n] for n in runs["set_plain"]],
        "coverage_mb": [bundle.run_coverage(r) / 1e6 for r in runs["run_id"]],
        "n_sig": [sizes[lbl] for lbl in runs["set_label"]],
        "n_genes": [len(bundle.run_scores(r)) for r in runs["run_id"]],
        "series": ["|".join(str(row[d]) for d in series_dims) for _, row in runs.iterrows()],
        "hex": hexes, "symbol": symbols, "colour_key": colour_keys, "shape_key": shape_keys,
    })
    chart(st, plots.coverage_scatter(cov, f"Significant genes vs coverage ({sig.describe()})",
                                      colour_legend, shape_legend, colour_by, shape_by), width="stretch")
    st.caption("Coverage is the genome spanned by the genes a run scored, overlapping genes "
               "counted once. Larger positional windows or extra mapping sources reach more "
               "genes; this shows whether the extra coverage buys more significant genes. "
               "Sets that are identical apart from the chosen setting are joined by a line; with shading on, a "
               "darker shade is a larger positional window.")

with tab_table:
    union = sorted(set().union(*sets.values()))
    query = st.text_input("Search genes", placeholder="Gene symbol or Ensembl ID, several separated by commas",
                          help="Matches part of a symbol or ID, among all genes: also ones that are not "
                               "significant in any set (and so not in the table otherwise).",
                          key="cmp_gene_search")
    tokens = [t.strip().upper() for t in re.split(r"[,;\s]+", query) if t.strip()]
    if tokens:
        ids = bundle.symbol.index.astype(str)
        syms = bundle.symbol.astype(str).str.upper()
        hit = np.zeros(len(ids), dtype=bool)
        for tok in tokens:
            hit |= ids.str.upper().str.contains(tok, regex=False) | syms.str.contains(tok, regex=False).to_numpy()
        shown = list(ids[hit][:300])
        st.caption(f"{len(shown)} genes match" + (" (first 300 shown)." if hit.sum() > 300 else "."))
    else:
        shown = union
    if not shown:
        st.info("No genes to show." if tokens else "No significant genes.")
    else:
        table = gene_frame(shown)
        member = pd.DataFrame({k: [g in v for g in shown] for k, v in sets.items()}, index=shown)
        table.insert(1, "significant in", member.sum(axis=1).to_numpy())
        if diff_pair:  # two runs: the largest changes first, in either direction
            table = table.sort_values(DIFF, key=lambda d: d.abs(), ascending=False, na_position="last")
            st.caption(f"{DIFF} = Z in {clean[diff_pair[1]]} minus Z in {clean[diff_pair[0]]} (more extensions "
                       "minus fewer; same extensions: larger window minus smaller); sorted by its size, either sign.")
        else:
            table = table.sort_values("significant in", ascending=False)
        gene_table(table, "cmp_tbl_all")
        st.download_button("Download CSV", table.to_csv().encode(), "compared_genes.csv", "text/csv")
