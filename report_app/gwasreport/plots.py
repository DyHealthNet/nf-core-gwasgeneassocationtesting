"""Plotly figure builders. Colours come from gwasreport.theme only."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .theme import base_layout, color_map, div_scale, palette, seq_scale

CHROM_ORDER = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


def _neglog(p):
    return -np.log10(np.clip(np.asarray(p, dtype=float), 1e-300, 1))


def upset(inter: pd.DataFrame, names, set_sizes: dict, title=""):
    """UpSet plot: intersection bars on top, membership matrix below, set sizes on the left.

    Every bar and matrix column carries its intersection row index as customdata, so a
    click on either selects the intersection.
    """
    pal = palette()
    k, m = len(inter), len(names)
    name_room = min(0.3, 0.02 + 0.0085 * max((len(n) for n in names), default=10))
    fig = make_subplots(rows=2, cols=2, column_widths=[0.18, 0.82 - name_room], row_heights=[0.6, 0.4],
                        shared_xaxes="columns", shared_yaxes="rows",
                        horizontal_spacing=name_room, vertical_spacing=0.02,
                        specs=[[None, {}], [{}, {}]])
    xs = list(range(k))
    labels = [" ∩ ".join(n for n, on in zip(names, pat) if on) for pat in inter["pattern"]]
    fig.add_trace(go.Bar(
        x=xs, y=inter["size"], marker=dict(color=pal.categorical[0], cornerradius=4),
        customdata=np.arange(k), text=inter["size"], textposition="outside",
        textfont=dict(color=pal.ink_secondary, size=11), cliponaxis=False,
        hovertext=labels, hovertemplate="%{hovertext}<br><b>%{y} genes</b><extra></extra>",
        name="Intersection size", showlegend=False), row=1, col=2)

    # Membership matrix: one dot per (set, intersection), linked within a column.
    for j, pat in enumerate(inter["pattern"]):
        on = [i for i, v in enumerate(pat) if v]
        if len(on) > 1:
            fig.add_trace(go.Scatter(x=[j, j], y=[min(on), max(on)], mode="lines",
                                     line=dict(color=pal.ink_secondary, width=2),
                                     hoverinfo="skip", showlegend=False), row=2, col=2)
    mx, my, mc, mcd, mtext = [], [], [], [], []
    for j, pat in enumerate(inter["pattern"]):
        for i, v in enumerate(pat):
            mx.append(j)
            my.append(i)
            mc.append(pal.ink_secondary if v else pal.absent)
            mcd.append(j)
            mtext.append(labels[j])
    fig.add_trace(go.Scatter(x=mx, y=my, mode="markers", customdata=mcd, hovertext=mtext,
                             marker=dict(size=11, color=mc, line=dict(width=2, color=pal.surface)),
                             hovertemplate="%{hovertext}<extra></extra>", showlegend=False),
                  row=2, col=2)

    sizes = [set_sizes[n] for n in names]
    fig.add_trace(go.Bar(y=list(range(m)), x=sizes, orientation="h",
                         marker=dict(color=pal.muted, cornerradius=4),
                         text=sizes, textposition="outside", cliponaxis=False,
                         textfont=dict(color=pal.ink_secondary, size=11),
                         hovertext=names, hovertemplate="%{hovertext}<br>%{x} genes<extra></extra>",
                         showlegend=False), row=2, col=1)

    base_layout(fig, height=360 + 26 * m, title=title, bargap=0.35)
    fig.update_xaxes(visible=False, row=2, col=2)
    fig.update_xaxes(showticklabels=False, showgrid=False, row=1, col=2)
    fig.update_xaxes(range=[max(sizes, default=1) * 1.35, 0], showticklabels=False,
                     showgrid=False, zeroline=False, row=2, col=1)
    fig.update_yaxes(title_text="Genes in intersection", row=1, col=2)
    fig.update_yaxes(tickvals=list(range(m)), autorange="reversed", showgrid=False,
                     showticklabels=False, row=2, col=1)
    fig.update_yaxes(tickvals=list(range(m)), ticktext=names, showticklabels=True,
                     showgrid=False, zeroline=False, tickfont=dict(color=pal.ink_secondary),
                     row=2, col=2)
    return fig


def counts_bar(labels, counts, title, xlabel="Significant genes"):
    pal = palette()
    fig = go.Figure(go.Bar(y=labels, x=counts, orientation="h",
                           marker=dict(color=pal.categorical[0], cornerradius=4),
                           text=counts, textposition="outside", cliponaxis=False,
                           textfont=dict(color=pal.ink_secondary),
                           hovertemplate="%{y}<br>%{x}<extra></extra>"))
    base_layout(fig, height=120 + 28 * len(labels), title=title)
    fig.update_yaxes(autorange="reversed")
    fig.update_xaxes(title_text=xlabel)
    return fig


def heatmap(matrix: pd.DataFrame, title, zmin=0, zmax=1, diverging=False, fmt=".2f",
            colorbar_title=""):
    fig = go.Figure(go.Heatmap(
        z=matrix.to_numpy(), x=list(matrix.columns), y=list(matrix.index),
        zmin=zmin, zmax=zmax, zmid=0 if diverging else None,
        colorscale=div_scale() if diverging else seq_scale(),
        texttemplate="%{z:" + fmt + "}", xgap=2, ygap=2,
        colorbar=dict(title=colorbar_title, thickness=12),
        hovertemplate="%{y}<br>%{x}<br><b>%{z:" + fmt + "}</b><extra></extra>"))
    n = len(matrix)
    base_layout(fig, height=max(320, 140 + 34 * n), title=title)
    fig.update_yaxes(autorange="reversed", showgrid=False)
    fig.update_xaxes(showgrid=False, tickangle=-35)
    return fig


def _one_per_locus(hits: pd.DataFrame, n, min_gap):
    """The n strongest hits, skipping any hit closer than `min_gap` (plot x units) to a label."""
    picked = []
    for _, r in hits.sort_values("y", ascending=False).iterrows():
        if len(picked) >= n:
            break
        if all(abs(r["x"] - p["x"]) > min_gap for p in picked):
            picked.append(r)
    return pd.DataFrame(picked, columns=hits.columns)


def manhattan(df: pd.DataFrame, threshold=None, label_top=10, highlight=(), title=""):
    """Gene-level Manhattan plot. df: gene, symbol, chr, start, p, sig (bool)."""
    pal = palette()
    d = df.dropna(subset=["chr", "start", "p"]).copy()
    d["chr"] = d["chr"].astype(str)
    d = d[d["chr"].isin(CHROM_ORDER)]
    d["chr_rank"] = d["chr"].map({c: i for i, c in enumerate(CHROM_ORDER)})
    d = d.sort_values(["chr_rank", "start"])
    sizes = d.groupby("chr_rank")["start"].max()
    offsets = sizes.cumsum().shift(fill_value=0)
    d["x"] = d["start"].astype(float) + d["chr_rank"].map(offsets)
    d["y"] = _neglog(d["p"])
    shade = [pal.sequential[3], pal.sequential[1]]

    fig = go.Figure()
    for parity in (0, 1):
        part = d[(d["chr_rank"] % 2 == parity) & ~d["sig"]]
        fig.add_trace(go.Scattergl(
            x=part["x"], y=part["y"], mode="markers",
            marker=dict(size=5, color=shade[parity]), customdata=part[["symbol", "gene", "chr"]],
            hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>chr%{customdata[2]}"
                          "<br>−log10 p = %{y:.2f}<extra></extra>",
            showlegend=False))
    sig = d[d["sig"]]
    fig.add_trace(go.Scattergl(
        x=sig["x"], y=sig["y"], mode="markers", name="Significant",
        marker=dict(size=6, color=pal.categorical[1], line=dict(width=0.5, color=pal.surface)),
        customdata=sig[["symbol", "gene", "chr"]],
        hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>chr%{customdata[2]}"
                      "<br>−log10 p = %{y:.2f}<extra></extra>"))
    min_gap = 0.03 * (d["x"].max() - d["x"].min()) if len(d) else 0
    labelled = pd.concat([_one_per_locus(sig, label_top, min_gap),
                          d[d["gene"].isin(highlight)]]).drop_duplicates("gene")
    for _, r in labelled.iterrows():
        fig.add_annotation(x=r["x"], y=r["y"], text=r["symbol"], showarrow=True, arrowhead=0,
                           arrowcolor=pal.muted, ax=0, ay=-18, font=dict(size=10, color=pal.ink))
    if threshold is not None:
        fig.add_hline(y=-np.log10(threshold), line=dict(color=pal.muted, dash="dash", width=1))
    centers = d.groupby("chr_rank")["x"].median()
    base_layout(fig, height=440, title=title)
    fig.update_xaxes(tickvals=centers.to_numpy(), ticktext=[CHROM_ORDER[i] for i in centers.index],
                     showgrid=False, title_text="Chromosome")
    fig.update_yaxes(title_text="−log10 p", rangemode="tozero")
    return fig


def qq(pvals: dict, lambdas: dict, title="QQ plot"):
    """Gene-level QQ plot; up to MAX_SCATTER_SERIES runs overlaid, in the first (all-pairs safe) slots."""
    pal = palette()
    colors = {name: pal.categorical[i] for i, name in enumerate(pvals)}
    fig = go.Figure()
    top = 0
    for name, p in pvals.items():
        obs = np.sort(_neglog(p.dropna()))[::-1]
        n = obs.size
        exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
        keep = (obs > 2) | (np.random.default_rng(0).random(n) < min(1, 3000 / max(n, 1)))
        top = max(top, exp.max() if n else 0)
        fig.add_trace(go.Scattergl(x=exp[keep], y=obs[keep], mode="markers",
                                   name=f"{name} (λ = {lambdas.get(name, np.nan):.2f})",
                                   marker=dict(size=6, color=colors[name]),
                                   hovertemplate="expected %{x:.2f}<br>observed %{y:.2f}<extra></extra>"))
    fig.add_trace(go.Scatter(x=[0, top], y=[0, top], mode="lines", hoverinfo="skip",
                             line=dict(color=pal.muted, dash="dash", width=1), showlegend=False))
    base_layout(fig, height=440, title=title)
    fig.update_xaxes(title_text="Expected −log10 p")
    fig.update_yaxes(title_text="Observed −log10 p")
    return fig


def z_scatter(df: pd.DataFrame, a, b, sig_a, sig_b, rho, title=""):
    """df: index gene, columns a, b (Z), symbol. sig_a/sig_b: boolean Series on genes."""
    pal = palette()
    cat = np.select([sig_a & sig_b, sig_a & ~sig_b, ~sig_a & sig_b],
                    ["Significant in both", f"Only {a}", f"Only {b}"], "Neither")
    styles = {"Neither": (pal.axis, 4), "Significant in both": (pal.categorical[0], 8),
              f"Only {a}": (pal.categorical[1], 8), f"Only {b}": (pal.categorical[2], 8)}
    fig = go.Figure()
    for name in ["Neither", "Significant in both", f"Only {a}", f"Only {b}"]:
        part = df[cat == name]
        color, size = styles[name]
        fig.add_trace(go.Scattergl(
            x=part[a], y=part[b], mode="markers", name=f"{name} ({len(part)})",
            marker=dict(size=size, color=color,
                        line=dict(width=1 if size > 4 else 0, color=pal.surface)),
            customdata=np.column_stack([part["symbol"], part.index]),
            hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>"
                          f"{a}: %{{x:.2f}}<br>{b}: %{{y:.2f}}<extra></extra>"))
    lo = float(np.nanmin(df[[a, b]].to_numpy())) if len(df) else 0
    hi = float(np.nanmax(df[[a, b]].to_numpy())) if len(df) else 1
    fig.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", hoverinfo="skip",
                             line=dict(color=pal.muted, dash="dash", width=1), showlegend=False))
    base_layout(fig, height=520, title=title or f"Z statistics (Spearman ρ = {rho:.2f})")
    fig.update_xaxes(title_text=f"Z · {a}")
    fig.update_yaxes(title_text=f"Z · {b}")
    return fig


def topk_lines(ks, curves: dict, all_levels, ref):
    colors = color_map(list(curves), all_levels)
    fig = go.Figure()
    used = set()
    for name, ys in curves.items():
        pts = [(k, y) for k, y in zip(ks, ys) if y is not None and not np.isnan(y)]
        used.update(k for k, _ in pts)
        fig.add_trace(go.Scatter(x=[k for k, _ in pts], y=[y for _, y in pts], mode="lines+markers",
                                 name=name, line=dict(width=2, color=colors[name]), marker=dict(size=8),
                                 hovertemplate=f"{name}<br>top %{{x}}: %{{y:.0%}}<extra></extra>"))
    base_layout(fig, height=380, title=f"Top-k agreement with {ref}", hovermode="x unified")
    fig.update_xaxes(title_text="k (top genes by p)", type="log", tickvals=sorted(used), showgrid=False)
    fig.update_yaxes(title_text="Shared top-k genes", tickformat=".0%", range=[0, 1.02])
    return fig


def snps_per_gene_box(df: pd.DataFrame, order):
    pal = palette()
    fig = go.Figure()
    for name in order:
        vals = df.loc[df["label"] == name, "n_snps"]
        fig.add_trace(go.Box(y=vals.clip(lower=1), name=name, boxpoints=False,
                             marker_color=pal.categorical[0], line=dict(width=1.5),
                             showlegend=False))
    base_layout(fig, height=500, title="SNPs per mapped gene")
    fig.update_yaxes(type="log", dtick=1, title_text="SNPs per gene (log)")
    fig.update_xaxes(tickangle=-35, automargin=True, showgrid=False)
    return fig


def gene_heatmap(df: pd.DataFrame, title):
    """df: rows = mapping label, columns = method, values = −log10 p."""
    fig = go.Figure(go.Heatmap(
        z=df.to_numpy(), x=list(df.columns), y=list(df.index), colorscale=seq_scale(),
        zmin=0, texttemplate="%{z:.1f}", xgap=2, ygap=2,
        colorbar=dict(title="−log10 p", thickness=12),
        hovertemplate="%{y}<br>%{x}<br><b>−log10 p = %{z:.2f}</b><extra></extra>"))
    base_layout(fig, height=max(260, 120 + 30 * len(df)), title=title)
    fig.update_yaxes(autorange="reversed", showgrid=False)
    fig.update_xaxes(showgrid=False)
    return fig


def z_box(zs: dict, title="Gene Z-score distributions"):
    """zs: set label -> Series of Z statistics, in display order."""
    pal = palette()
    fig = go.Figure()
    for name, vals in zs.items():
        fig.add_trace(go.Box(y=vals.to_numpy(), name=name, boxpoints="outliers",
                             marker=dict(color=pal.categorical[0], size=3, opacity=0.5),
                             line=dict(width=1.5), showlegend=False,
                             hoverinfo="y"))
    fig.add_hline(y=0, line=dict(color=pal.muted, dash="dash", width=1))
    base_layout(fig, height=480, title=title)
    fig.update_yaxes(title_text="Z statistic")
    fig.update_xaxes(tickangle=-35, automargin=True, showgrid=False)
    return fig


def coverage_scatter(df: pd.DataFrame, title):
    """df: one row per set with label, coverage_mb, n_sig, n_genes; drawn in row order."""
    pal = palette()
    labelled = len(df) <= 6  # more labels collide; hover still names every point
    fig = go.Figure(go.Scatter(
        x=df["coverage_mb"], y=df["n_sig"], mode="markers+text" if labelled else "markers",
        text=df["label"],
        textposition="top center", textfont=dict(color=pal.ink_secondary, size=11),
        marker=dict(size=11, color=pal.categorical[0], line=dict(width=1, color=pal.surface)),
        customdata=df[["n_genes"]].to_numpy(), cliponaxis=False,
        hovertemplate="<b>%{text}</b><br>coverage %{x:,.0f} Mb<br>"
                      "significant %{y}<br>genes scored %{customdata[0]:,}<extra></extra>"))
    base_layout(fig, height=460, title=title)
    ticks = [m * 10 ** e for e in range(-1, 5) for m in (1, 2, 5)]
    lo, hi = df["coverage_mb"].min(), df["coverage_mb"].max()
    ticks = [t for t in ticks if lo / 2 <= t <= hi * 2]
    fig.update_xaxes(title_text="Genome covered by scored genes (Mb, log)", type="log",
                     tickvals=ticks, ticktext=[f"{t:,g}" for t in ticks])
    fig.update_yaxes(title_text="Significant genes", rangemode="tozero")
    return fig
