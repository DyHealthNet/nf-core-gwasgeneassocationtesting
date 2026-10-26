import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport.filters import publish, seed
from gwasreport.stats import significant
from gwasreport.locus_ui import locus_controls, locus_section

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
genes = bundle.genes

st.title("Gene lookup")
seed("gene_q", "")
query = st.text_input("Gene symbol or Ensembl ID", key="gene_q", placeholder="e.g. DRD2 or ENSG00000149295")
publish("gene_q")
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
choice = st.selectbox("Matches", matches["gene"],
                      format_func=lambda g: f"{bundle.symbol.get(g, g)} ({g})")
g = genes.set_index("gene").loc[choice]
st.subheader(f"{g['symbol']} · {choice}")
st.caption(f"chr{g['chr']}:{g['start']:,}–{g['end']:,} ({g['strand']})" if pd.notna(g["start"]) else "")

hits = bundle.scores[bundle.scores["gene"] == choice].merge(bundle.runs, on="run_id")
if hits.empty:
    st.info("No run scored this gene; none of the mappings assigned SNPs to it.")
else:
    hits["significant"] = [bool(significant(bundle, r, sig).get(choice, False)) for r in hits["run_id"]]
    hits["-log10 p"] = -np.log10(hits["p"].clip(lower=1e-300))
    st.markdown(f"Significant in **{int(hits['significant'].sum())} of {len(hits)}** runs "
                f"({sig.describe()}).")
    gwas_list = sorted(hits["gwas"].unique())
    for tab, gwas in zip(st.tabs(gwas_list), gwas_list):
        sub = hits[hits["gwas"] == gwas]
        mat = sub.pivot_table(index="mapping_label", columns="method_label", values="-log10 p", aggfunc="first")
        chart(tab, plots.gene_heatmap(mat, f"{g['symbol']} in {gwas}"), width="stretch")
    st.dataframe(hits[["gwas", "mapping_label", "mapping_type", "eqtl_tissue", "hic_file", "method_label",
                       "nsnps", "zstat", "p", "significant"]].sort_values("p"),
                 hide_index=True, width="stretch", column_config={
                     "mapping_label": "mapping", "method_label": "method",
                     "zstat": st.column_config.NumberColumn("Z", format="%.2f"),
                     "p": st.column_config.NumberColumn(format="%.2e"),
                     "significant": st.column_config.CheckboxColumn()})

st.subheader("Mappings")
ms = bundle.mapping_stats.set_index("mapping_id")
mapped = bundle.mapping_genes[bundle.mapping_genes["gene"] == choice].set_index("mapping_id")["n_snps"]
table = pd.DataFrame({"mapping": ms["mapping_label"], "type": ms["mapping_type"],
                      "SNPs mapped to gene": mapped.reindex(ms.index).fillna(0).astype(int)})
st.dataframe(table.sort_values("SNPs mapped to gene", ascending=False), hide_index=True, width="stretch")

if bundle.has_snp_lists:
    snps = bundle.gene_snps(choice)
    if not snps.empty:
        snps["mapping"] = snps["mapping_id"].astype(str).map(ms["mapping_label"])
        with st.expander(f"SNPs assigned to {g['symbol']} ({snps['snp'].nunique()} unique)"):
            st.dataframe(snps[["mapping", "snp"]], hide_index=True, width="stretch")

    st.subheader("Locus")
    mapped_runs = (bundle.runs[bundle.runs["mapping_id"].astype(str).isin(snps["mapping_id"].astype(str))]
                   .drop_duplicates(["trait_id", "mapping_id"]))
    if mapped_runs.empty:
        st.info("No mapping assigns SNPs to this gene.")
    else:
        pick = st.selectbox("GWAS · mapping", mapped_runs.index,
                            format_func=lambda i: f"{mapped_runs.loc[i, 'gwas']} · {mapped_runs.loc[i, 'mapping_label']}")
        gap, _ = locus_controls("lookup")
        locus_section(bundle, choice, str(mapped_runs.loc[pick, "mapping_id"]),
                      mapped_runs.loc[pick, "trait_id"], gap, "lookup")
else:
    st.caption("SNP lists are not in this bundle. Build it with `--report_snp_lists` to see them "
               "and the locus plot.")
