"""Locus section of Gene lookup: the gene's Z per mapping above its track plot"""

import numpy as np
import pandas as pd
import streamlit as st

from gwasreport import plots
from gwasreport.chart import chart
from gwasreport import order as ordering
from gwasreport.labels import legend_blocks, mapping_grid
from gwasreport.locus import (SOURCES, blocks, chrom_key, flank, promoter,
                              snp_positions, tss)
from gwasreport.stats import significant

ALLCHR = "track_allchr"  # session key and cookie name of the "Show all chromosomes" choice
TRACK_PX = 1250  # about how wide the full-width track plot's panels are drawn
FLANK = 20_000  # bp shown around the gene and each far-away block


def mapped_snps(bundle, gene, mapping_id, trait_id, chrom=None):
    """snp, chr, pos, p (NaN: not in the GWAS) and, when the bundle has it, source of the SNPs one mapping
    links to `gene`: on chromosome `chrom` only, or on all (TOM and Hi-C can link other chromosomes)"""
    snps = bundle.gene_snps(gene)
    snps = snps[snps["mapping_id"].astype(str) == mapping_id]
    pos = snp_positions(snps["snp"], chrom, lookup=bundle.snp_coords)
    if "source" in snps:
        pos = pos.merge(snps.drop_duplicates("snp")[["snp", "source"]], on="snp", how="left")
    if pos.empty:
        return pos.assign(p=np.nan)
    pv = bundle.snp_pvalues(trait_id, pos["snp"])
    return pos.merge(pv, on="snp", how="left") if len(pv) else pos.assign(p=np.nan)


def _mapping_sources(stats_row, snps):
    """Source bits the mapping uses, bottom-up (SOURCES order); [0] when the bundle does not say"""
    if "source" not in snps:
        return [0]
    used = {1: pd.notna(stats_row.get("pos_up")), 2: pd.notna(stats_row.get("eqtl_tissue")),
            4: pd.notna(stats_row.get("hic_file")), 8: pd.notna(stats_row.get("tom_expr"))}
    seen = int(np.bitwise_or.reduce(snps["source"].fillna(0).astype(int).to_numpy())) if len(snps) else 0
    return [b for b in SOURCES if used[b] or seen & b] or [0]


def track_section(bundle, gene, gwas, sig, key="track"):
    """Gene overview in one GWAS (chosen by the page): the gene's Z in every mapping (one method), below it
    the track plot of one of those mappings with every panel (full width). A click on a bar shows that mapping"""
    row = bundle.genes.set_index("gene").loc[gene]
    hits = bundle.scores[bundle.scores["gene"] == gene].merge(bundle.runs, on="run_id")
    hits = hits[hits["gwas"] == gwas]
    if hits.empty:
        return
    c2, c3 = st.columns([1, 2])
    methods = ordering.methods(hits["method_label"])
    method = c2.selectbox("Method (bars)", methods, key=f"{key}_method")
    labels = (hits.assign(m=hits["mapping_id"].astype(str)).drop_duplicates("m")
              .set_index("m")["mapping_label"])
    mappings = ordering.sort_ids(bundle, labels.index)
    mkey = f"{key}_mapping"
    if st.session_state.get(f"{key}_goto") in mappings:
        st.session_state[mkey] = st.session_state.pop(f"{key}_goto")
    if st.session_state.get(mkey) not in mappings:
        st.session_state[mkey] = mappings[0]
    mapping = c3.selectbox("Mapping (track plot)", mappings, key=mkey, format_func=lambda m: labels[m])

    bars = hits[hits["method_label"] == method].copy()
    bars["mapping_id"] = bars["mapping_id"].astype(str)
    bars["significant"] = [bool(significant(bundle, r, sig).get(gene, False)) for r in bars["run_id"]]
    bars = bars.set_index("mapping_id", drop=False)
    bars = bars.loc[[m for m in mappings if m in bars.index]]
    bars = bars.loc[ordering.plot_order(st, f"{key}_bar_order", list(bars.index),
                                        metrics={"Z": bars["zstat"].to_dict()})]
    names, _, full = mapping_grid({m: labels[m] for m in bars.index}, focus=mapping)
    legend = legend_blocks([labels[m] for m in bars.index])
    bars = bars.assign(label=bars["mapping_id"].map(names), z=bars["zstat"])

    leg_col, plot_col = st.columns([1, 5], vertical_alignment="center")
    if legend:
        leg_col.markdown(f'<div style="font-size:0.85rem; line-height:1.6">{legend}</div>', unsafe_allow_html=True)
    event = chart(plot_col, plots.gene_z_bars(bars, mapping, title=f"{row['symbol']} · {method} · {gwas}"),
                  hover=full, width="stretch", key=f"{key}_bars_{mapping}", on_select="rerun",
                  selection_mode="points")
    picked = [p["customdata"][0] for p in event.selection.points if p.get("customdata")] \
        if event and event.selection else []
    if picked and picked[0] != mapping:
        st.session_state[f"{key}_goto"] = picked[0]
        st.rerun()
    st.caption(f"Z = −Φ⁻¹(p) of {row['symbol']} per mapping; significant = {sig.describe()}; the outlined one is "
               "shown below. Click a bar to show it.")

    if not bundle.has_snp_lists:
        st.caption("SNP lists are not in this bundle. Build it with `--report_snp_lists` to see the "
                   "SNPs each mapping links to the gene.")
        return
    trait_id = hits.loc[hits["mapping_id"].astype(str) == mapping, "trait_id"].iloc[0]
    run_id = bars.loc[mapping, "run_id"] if mapping in bars.index else None
    st.session_state.setdefault(f"{key}_gap", 100)
    gap = st.session_state[f"{key}_gap"] * 1000
    akey = f"{key}_allchr"
    if akey not in st.session_state:
        st.session_state[akey] = st.session_state.get(ALLCHR, st.context.cookies.get(ALLCHR) == "1")
    all_chr = st.session_state[akey]
    fig, notes, snps = track_figure(bundle, gene, mapping, trait_id, gap, title=f"{row['symbol']} · {labels[mapping]}",
                                    run_id=run_id, sig=sig, method=method, all_chr=all_chr)
    if fig is None:
        st.info(notes[0])
    else:
        chart(st, fig, width="stretch", key=f"{key}_tracks")
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    c1.select_slider("Merge sites closer than", [10, 25, 50, 100, 250, 500, 1000],
                     format_func=lambda v: f"{v} kb", key=f"{key}_gap",
                     help="Sites closer together than this share one panel; the stretches between "
                          "panels are cut out (the map below shows where each panel lies).")
    c2.toggle("Show all chromosomes", key=akey,
              help="Also the SNPs the mapping links from other chromosomes (TOM, Hi-C), one panel per chromosome. "
                   "Off: only the gene's chromosome is zoomed; the map below still shows all.")
    st.session_state[ALLCHR] = all_chr
    st.html(f'<script>document.cookie = "{ALLCHR}={int(all_chr)}; path=/; max-age=31536000; SameSite=Lax";</script>',
            unsafe_allow_javascript=True)
    if fig is None:
        return
    st.caption(" ".join(notes))
    if len(snps):
        st.download_button(f"Download the {len(snps):,} SNPs of this mapping (CSV)",
                           snp_table(snps, row).to_csv(index=False).encode(), mime="text/csv",
                           file_name=f"{row['symbol']}_{mapping}_{gwas}_snps.csv".replace(" ", "_"),
                           key=f"{key}_snps_dl")


def snp_table(snps, row):
    """The SNPs of the track plot as a table: position, kb from the TSS (on the gene's chromosome),
    linking sources and GWAS p"""
    same = snps["chr"].astype(str) == str(row["chr"]).replace("chr", "")
    kb = (snps["pos"] - tss(row["start"], row["end"], row["strand"])) / 1e3
    out = snps.assign(kb_from_tss=kb.where(same))
    if "source" in snps:
        out["sources"] = snps["source"].fillna(0).astype(int).map(
            lambda m: "+".join(v for b, v in SOURCES.items() if m & b) or "n/a")
    cols = ["snp", "chr", "pos", "kb_from_tss", *(["sources"] if "source" in snps else []), "p"]
    return out[cols].rename(columns={"p": "gwas_p"})


def _score_cap(bundle, run_id, sig, p):
    """−log10 of the run's significance threshold: the largest significant p, else Bonferroni 0.05"""
    hit = significant(bundle, run_id, sig) if sig is not None else pd.Series(dtype=bool)
    thr = p[hit.reindex(p.index, fill_value=False)].max() if hit.any() else 0.05 / max(int(p.notna().sum()), 1)
    return float(-np.log10(max(thr, 1e-300)))


def track_figure(bundle, gene, mapping, trait_id, gap, title="", run_id=None, sig=None, method="", all_chr=True):
    """Track plot of `gene` under `mapping` with SNP p-values of `trait_id`, and its caption notes.
    With `run_id` (and the significance rule `sig`), neighbouring genes are shaded by their score in it;
    without `all_chr`, only the gene's chromosome is drawn.

    Returns (fig, notes, all SNPs the mapping links to the gene), or (None, [reason], those SNPs or None)
    when there is nothing to draw"""
    row = bundle.genes.set_index("gene").loc[gene]
    if pd.isna(row["start"]):
        return None, ["This gene has no coordinates in the annotation."], None
    snps = mapped_snps(bundle, gene, mapping, trait_id)
    stats = bundle.mapping_stats.set_index(bundle.mapping_stats["mapping_id"].astype(str)).loc[mapping]
    if snps.empty:
        return None, ["This mapping links no SNPs to it."], None
    gchr = str(row["chr"]).replace("chr", "")
    every = snps
    hidden = snps[snps["chr"].astype(str) != gchr]
    if all_chr:
        hidden = hidden.iloc[:0]
    else:
        snps = snps[snps["chr"].astype(str) == gchr]
        if snps.empty:
            return None, ["This mapping links no SNPs on the gene's own chromosome to it; switch on "
                          "“Show all chromosomes” to see the others."], every
    g = {"symbol": row["symbol"], "chr": gchr, "start": int(row["start"]),
         "end": int(row["end"]), "strand": row["strand"]}
    window = (flank(g["start"], g["end"], g["strand"], stats.get("pos_up"), stats.get("pos_down"))
              if pd.notna(stats.get("pos_up")) else None)
    if window == (g["start"], g["end"]):
        window = None
    prom = promoter(g["start"], g["end"], g["strand"])
    anchor = (min(g["start"], prom[0], *(window or ())), max(g["end"], prom[1], *(window or ())))
    spans = []
    for c in sorted({gchr, *snps["chr"].astype(str)}, key=chrom_key):
        pos = snps.loc[snps["chr"].astype(str) == c, "pos"]
        if c == gchr:
            own, idx = blocks(pos, anchor, gap, FLANK)
            anchor_idx = len(spans) + idx
        else:
            own = [(max(int(pos.min()) - FLANK, 0), int(pos.max()) + FLANK)]
        spans += [(c, s, e) for s, e in own]
    sources = _mapping_sources(stats, snps)
    genes = bundle.genes[bundle.genes["start"].notna()].assign(chr=lambda d: d["chr"].astype(str).str.replace("chr", ""))
    if bundle.has_gene_types:
        genes = genes[genes["gene_type"] == "protein_coding"]
    near = []
    for c, s, e in spans:
        here = genes[(genes["chr"] == c) & (genes["end"] >= s) & (genes["start"] <= e)]
        if c != gchr:
            pos = np.sort(snps.loc[snps["chr"].astype(str) == c, "pos"].to_numpy())
            here = here[np.searchsorted(pos, here["end"], side="right") > np.searchsorted(pos, here["start"])]
        near.append(here)
    near = pd.concat(near)
    near = near.drop_duplicates("gene")[["gene", "symbol", "chr", "start", "end"]].astype({"start": int, "end": int})
    p_cap = None
    if run_id is not None:
        scores = bundle.run_scores(run_id)
        near = near.assign(p=near["gene"].map(scores["p"]), z=near["gene"].map(scores["zstat"]))
        p_cap = _score_cap(bundle, run_id, sig, scores["p"])
    map_spans = [(c, max(int(h["pos"].min()) - FLANK, 0), int(h["pos"].max()) + FLANK)
                 for c, h in hidden.groupby(hidden["chr"].astype(str))]
    fig = plots.locus_tracks(g, bundle.gene_exons(gene), snps, near, spans, anchor_idx, sources, window=window,
                             title=title, plot_px=TRACK_PX, p_cap=p_cap, map_spans=map_spans, map_snps=hidden)

    notes = [f"Top: GWAS −log10 p of every SNP the mapping links to {row['symbol']}, coloured by the extension "
             "that linked it (grey: the positional window only). Below: one lane per source with a tick per "
             "SNP it links, and how many. x is kb from the TSS (genomic orientation) on the gene's chromosome, "
             "the position in Mb on others; the map below has one part per chromosome."]
    if p_cap:
        notes.append(f"Other protein-coding genes are shaded by their {method} p in this run, fully from the "
                     f"significance threshold ({sig.describe()}) on; hover shows Z and p.")
    if "source" not in snps:
        notes.append("This bundle does not record which source linked each SNP, so all share one lane.")
    if len(hidden):
        src = hidden["source"].fillna(0).astype(int) if "source" in hidden else pd.Series(0, index=hidden.index)
        per = ", ".join(f"{int(((src & b) > 0).sum()):,} {name}" for b, name in SOURCES.items() if ((src & b) > 0).any())
        notes.append(f"{len(hidden):,} linked SNPs on {hidden['chr'].nunique()} other chromosomes are shown in the map "
                     f"only, without a zoomed panel{f' ({per})' if per else ''}; the lane counts leave them out.")
    if len(spans) > 20:
        notes.append(f"{len(spans)} panels: raise “Merge sites closer than” to join neighbouring ones into "
                     "wider panels.")
    if len(snps) and snps["p"].isna().all():
        notes.append("No SNP p-values for this GWAS in the bundle (meta-analyses have none), so only the lanes "
                     "are drawn.")
    elif snps["p"].isna().any():
        notes.append(f"{int(snps['p'].isna().sum()):,} linked SNPs are not in the GWAS: they are in the lanes "
                     "but not in the p-value plot.")
    return fig, notes, every
