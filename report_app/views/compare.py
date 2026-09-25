import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.filters import ANY, cascade, publish, seed
from gwasreport.stats import (gene_sets, intersections, jaccard_matrix, significant, spearman,
                              topk_overlap, zstat_table)
from gwasreport.theme import MAX_CATEGORICAL

bundle = st.session_state["bundle"]
sig, common_only = st.session_state["significance"]
dims = bundle.varying_dims

st.title("Compare")
st.caption("Choose one dimension to compare across and fix the others. Each matching run "
           "becomes one gene set: the genes it calls significant under the sidebar rule.")

if not dims:
    st.info("All runs share the same settings, so there is nothing to compare.")
    st.stop()

default_across = next((d for d in ("tissue_group", "tissue", "method_label") if d in dims), next(iter(dims)))
seed("cmp_across", default_across, lambda v: v if v in dims else default_across)
across = st.selectbox("Compare across", list(dims), format_func=dims.get, key="cmp_across")
publish("cmp_across")

defaults = {"gwas": sorted(bundle.runs["gwas"].unique())[0]}
if "MAGMA" in set(bundle.runs["method_label"]):
    defaults["method_label"] = "MAGMA"
if "eQTL" in set(bundle.runs["mapping_type"]):
    defaults["mapping_type"] = "eQTL"
fixed = {d: lbl for d, lbl in dims.items() if d != across}
with st.expander("Keep fixed", expanded=True):
    runs, chosen = cascade(bundle.runs, fixed, "cmp", defaults=defaults)

runs = runs.copy()
still_varying = [d for d in fixed if runs[d].nunique() > 1]
runs["set_label"] = runs[across]
if still_varying:
    runs["set_label"] += " · " + runs[still_varying].agg(" · ".join, axis=1)
runs = runs.sort_values("set_label")

if len(runs) < 2:
    st.warning(f"Only {len(runs)} run matches. Set more of the fixed dimensions to {ANY}.")
    st.stop()
if still_varying:
    st.caption("Besides " + dims[across] + ", these still differ between the sets: "
               + ", ".join(dims[d] for d in still_varying) + ".")

all_labels = list(runs["set_label"])
seed("cmp_sets", all_labels[:MAX_CATEGORICAL])
st.session_state["cmp_sets"] = [s for s in st.session_state["cmp_sets"] if s in all_labels] \
    or all_labels[:MAX_CATEGORICAL]
picked = st.multiselect("Sets", all_labels, key="cmp_sets",
                        help="Every matching run is listed. Up to 8 get distinct colours in line charts.")
if len(picked) < 2:
    st.info("Pick at least two sets.")
    st.stop()
runs = runs[runs["set_label"].isin(picked)]

sets = gene_sets(bundle, runs, sig, common_only)
sizes = {k: len(v) for k, v in sets.items()}
st.plotly_chart(plots.counts_bar(list(sizes), list(sizes.values()),
                                 f"Significant genes per set ({sig.describe()})"),
                width="stretch")

tab_upset, tab_sim, tab_zdist, tab_scatter, tab_topk, tab_cov, tab_table = st.tabs(
    ["Overlap (UpSet)", "Similarity", "Z distributions", "Z scatter", "Top-k agreement",
     "Coverage", "Gene table"])
wide = zstat_table(bundle, runs, common_only)


def gene_frame(genes):
    cols = {}
    for _, row in runs.iterrows():
        sc = bundle.run_scores(row["run_id"])
        cols[f"p · {row['set_label']}"] = sc["p"].reindex(genes)
    df = pd.DataFrame(cols, index=pd.Index(genes, name="gene"))
    df.insert(0, "symbol", bundle.symbol.reindex(genes).fillna(pd.Series(genes, index=genes)).to_numpy())
    return df


with tab_upset:
    c1, c2, c3 = st.columns(3)
    min_size = c1.slider("Minimum intersection size", 1, max(2, max(sizes.values(), default=1)), 1)
    max_bars = c2.slider("Maximum bars", 5, 60, 30)
    sort_by = c3.radio("Sort by", ["size", "degree"], horizontal=True)
    inter, names = intersections(sets, min_size=min_size, max_bars=max_bars, sort_by=sort_by)
    if inter.empty:
        st.info("No significant genes in the selected sets under the current rule.")
    else:
        event = st.plotly_chart(plots.upset(inter, names, sizes), key="upset", width="stretch",
                                on_select="rerun", selection_mode="points")
        chosen_idx = sorted({int(np.ravel(p["customdata"])[0]) for p in event.selection.points
                             if p.get("customdata") is not None}) if event and event.selection else []
        if not chosen_idx:
            st.caption("Click a bar or matrix column to list its genes.")
        else:
            genes = sorted({g for i in chosen_idx for g in inter.loc[i, "genes"]})
            st.subheader(f"{len(genes)} genes in the selected intersection(s)")
            table = gene_frame(genes)
            st.dataframe(table, width="stretch",
                         column_config={c: st.column_config.NumberColumn(format="%.2e")
                                        for c in table.columns if c.startswith("p · ")})
            st.download_button("Download CSV", table.to_csv().encode(), "intersection_genes.csv",
                               "text/csv")

with tab_sim:
    c1, c2 = st.columns(2)
    jac = jaccard_matrix(sets)
    c1.plotly_chart(plots.heatmap(jac, "Jaccard index of significant genes", colorbar_title="Jaccard"),
                    width="stretch")
    rho = spearman(wide)
    c2.plotly_chart(plots.heatmap(rho, "Spearman correlation of Z statistics", zmin=-1, zmax=1,
                                  diverging=True, colorbar_title="ρ"), width="stretch")
    st.caption("Correlations use the genes both runs scored"
               + (" (restricted to genes scored in every set)." if common_only else "."))

with tab_zdist:
    st.plotly_chart(plots.z_box({c: wide[c].dropna() for c in wide.columns}), width="stretch")
    st.caption("Z statistics of every gene each run scored"
               + (", restricted to genes scored in every set." if common_only else ".")
               + " Shifts or wider spreads show systematic differences between the runs.")

with tab_scatter:
    c1, c2 = st.columns(2)
    a = c1.selectbox("x axis", picked, index=0)
    b = c2.selectbox("y axis", picked, index=1)
    if a == b:
        st.info("Pick two different sets.")
    else:
        run_a = runs.loc[runs["set_label"] == a, "run_id"].iloc[0]
        run_b = runs.loc[runs["set_label"] == b, "run_id"].iloc[0]
        df = pd.DataFrame({a: bundle.run_scores(run_a)["zstat"],
                           b: bundle.run_scores(run_b)["zstat"]}).dropna()
        df["symbol"] = bundle.symbol.reindex(df.index).fillna(pd.Series(df.index, index=df.index))
        sig_a = significant(bundle, run_a, sig).reindex(df.index, fill_value=False).to_numpy()
        sig_b = significant(bundle, run_b, sig).reindex(df.index, fill_value=False).to_numpy()
        r = df[[a, b]].rank().corr().iloc[0, 1] if len(df) > 2 else np.nan
        st.plotly_chart(plots.z_scatter(df, a, b, sig_a, sig_b, r), width="stretch")
        st.caption(f"{len(df)} genes scored in both runs.")

with tab_topk:
    ref = st.selectbox("Reference set", picked, key="cmp_topk_ref")
    others = [s for s in picked if s != ref][:MAX_CATEGORICAL]
    if len(picked) - 1 > MAX_CATEGORICAL:
        st.caption(f"Showing the first {MAX_CATEGORICAL} sets.")
    ks = [10, 20, 50, 100, 200, 500, 1000, 2000]
    p_ref = bundle.run_scores(runs.loc[runs["set_label"] == ref, "run_id"].iloc[0])["p"]
    curves = {s: topk_overlap(p_ref, bundle.run_scores(runs.loc[runs["set_label"] == s, "run_id"].iloc[0])["p"], ks)
              for s in others}
    st.plotly_chart(plots.topk_lines(ks, curves, all_labels, ref), width="stretch")
    st.caption("For each k: the share of the reference's k best genes that are also among "
               "the other set's k best, counted over genes both runs scored.")

with tab_cov:
    cov = pd.DataFrame({
        "label": runs["set_label"].to_numpy(),
        "coverage_mb": [bundle.run_coverage(r) / 1e6 for r in runs["run_id"]],
        "n_sig": [sizes[lbl] for lbl in runs["set_label"]],
        "n_genes": [len(bundle.run_scores(r)) for r in runs["run_id"]],
    })
    st.plotly_chart(plots.coverage_scatter(cov, f"Significant genes vs coverage ({sig.describe()})"),
                    width="stretch")
    st.caption("Coverage is the genome spanned by the genes a run scored, overlapping genes "
               "counted once. Larger positional windows or extra mapping sources reach more "
               "genes; this shows whether the extra coverage buys more significant genes. "
               "Compare across the window size to reproduce the MultiQC plot.")

with tab_table:
    union = sorted(set().union(*sets.values()))
    if not union:
        st.info("No significant genes.")
    else:
        table = gene_frame(union)
        member = pd.DataFrame({k: [g in v for g in union] for k, v in sets.items()}, index=union)
        table.insert(1, "significant in", member.sum(axis=1).to_numpy())
        table = table.sort_values("significant in", ascending=False)
        st.dataframe(table, width="stretch",
                     column_config={c: st.column_config.NumberColumn(format="%.2e")
                                    for c in table.columns if c.startswith("p · ")})
        st.download_button("Download CSV", table.to_csv().encode(), "compared_genes.csv", "text/csv")

publish("cmp_sets")
