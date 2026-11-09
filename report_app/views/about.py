import json

import streamlit as st

bundle = st.session_state["bundle"]

st.title("About this report")
st.markdown("""
**Runs.** A run is one gene-scoring method applied to one GWAS with one SNP-to-gene mapping.
Runs that share the GWAS and mapping share an analysis id, e.g. `magma_006332`,
`pascalx_006332` and `baseline-meanchi2_006332`.

**Significance** (sidebar) is called per run:

| Rule | A gene is significant when |
|---|---|
| Bonferroni | p < α / (number of genes the run scored) |
| FDR | Benjamini–Hochberg q < α |
| Nominal p | p < α |
| Top N | it is among the run's N lowest p-values |

**Only genes scored in all compared runs.** Mappings assign SNPs to different genes, so a
gene can be missing from a run simply because its mapping never reached it. With this on,
comparisons are limited to genes every compared run scored.

**Track plot** (Gene lookup) needs a bundle built with `--report_snp_lists`. One panel zooms
on the gene: exons, strand, TSS and the positional window. Every cluster of linked SNPs farther
away gets its own panel and the stretches in between are cut out; the minimap below shows where
they sit. Above the gene, one lane per mapping source marks the SNPs it linked, and (when the
GWAS has SNP p-values) the SNPs are plotted as −log10 p, coloured by the extension that linked them.

**Links.** Each page writes its settings to the address bar. Bookmark or share the URL to
come back to the same view.
""")

st.subheader("Bundle")
st.code(json.dumps(bundle.meta, indent=2), language="json")
st.caption(f"Loaded from `{bundle.root}`")
