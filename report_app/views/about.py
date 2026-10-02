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

**Tissue group** joins tissues that are named differently by eQTL and Hi-C sources, such as
*Brain_Cortex* and *Dorsolateral_Prefrontal_Cortex* → *Cortex*. The pipeline's
`--report_tissue_map` YAML defines the groups.

**Locus plots** (Gene lookup, and the top genes on Gene scores) need a bundle built with
`--report_snp_lists`. The first panel zooms on the gene: exons, strand, TSS and a fixed promoter
(TSS −2 kb to +0.5 kb, independent of any mapping's own window). Every cluster of linked SNPs
farther away gets its own panel and the stretches in between are cut out; the line on top shows
where they sit on the chromosome. SNPs are coloured by their GWAS p-value; grey ticks are mapped
SNPs the GWAS does not contain.

**Links.** Each page writes its settings to the address bar. Bookmark or share the URL to
come back to the same view.
""")

st.subheader("Bundle")
st.code(json.dumps(bundle.meta, indent=2), language="json")
st.caption(f"Loaded from `{bundle.root}`")
