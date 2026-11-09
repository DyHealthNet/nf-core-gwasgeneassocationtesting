"""Plotly figure builders. Colours come from gwasreport.theme only."""

import re

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .locus import GENOME_WIDE_P, lanes, promoter, tss
from .theme import base_layout, color_map, div_scale, palette, seq_scale

CHROM_ORDER = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


def _neglog(p):
    return -np.log10(np.clip(np.asarray(p, dtype=float), 1e-300, 1))


UPSET_MIN_WIDTH = 1100  # few sets and bars: the plot keeps this width
UPSET_MAX_WIDTH = 1500  # about the content area of a wide screen; beyond it the plot would scroll sideways
UPSET_BARS_PX = 140     # the mirrored set-size bars on the left
UPSET_COLUMN_PX = 36    # one intersection (bar and matrix column)
UPSET_MARGIN_PX = 40    # left and right


def upset(inter: pd.DataFrame, names, set_sizes: dict, title="", hover=None):
    """UpSet plot: intersection bars on top, membership matrix below, set sizes on the left.

    Every bar and matrix column carries its intersection row index as customdata, so a
    click on either selects the intersection.
    """
    pal = palette()
    k, m = len(inter), len(names)
    # Set sizes are mirrored bars on the left, the set names sit right of them as the tick labels of that
    # axis, between the bars and the matrix. That gap is interior, so Plotly cannot size it by itself
    # (automargin only works at the outer edge). The plot therefore has a fixed width and the gap is the
    # longest name, estimated per character: grid labels are monospace (7.2 px at 12 px in the usual fonts;
    # 7.6 is used, since wider fallback fonts exist), plain names are proportional (about 5.8 px measured on
    # Streamlit's sans font; 6.2 is used). The width grows with the names and the number of bars, up to
    # UPSET_MAX_WIDTH; past that the matrix gets what the names leave.
    name_px = max((len(re.sub(r"<[^>]+>", "", str(n))) * (7.6 if "monospace" in str(n) else 6.2) for n in names),
                  default=0) + 24
    fixed = 2 * UPSET_MARGIN_PX + UPSET_BARS_PX + name_px
    matrix_px = max(k * UPSET_COLUMN_PX, 300)
    width = int(min(max(fixed + matrix_px, UPSET_MIN_WIDTH), max(UPSET_MAX_WIDTH, fixed + 300)))
    usable = width - 2 * UPSET_MARGIN_PX
    gap = name_px / usable
    bars = UPSET_BARS_PX / (usable - name_px)
    fig = make_subplots(rows=2, cols=2, column_widths=[bars, 1 - bars], row_heights=[0.5, 0.5],
                        shared_xaxes="columns", shared_yaxes="rows",
                        horizontal_spacing=gap, vertical_spacing=0.02,
                        specs=[[None, {}], [{}, {}]])
    xs = list(range(k))
    # tooltips use the full description when given; grid-padded names read badly there
    flat = [(hover or {}).get(n) or re.sub(r"\u00a0+", " ", str(n)) for n in names]
    labels = [" ∩ ".join(n for n, on in zip(flat, pat) if on) for pat in inter["pattern"]]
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
                         hovertext=flat, hovertemplate="%{hovertext}<br>%{x} genes<extra></extra>",
                         showlegend=False), row=2, col=1)

    # the bars on top are 2/3 of their former height; the matrix rows keep theirs
    base_layout(fig, height=int(0.8 * (420 + 34 * m - 40) + 40), title=title, bargap=0.35)
    fig.update_layout(width=width)
    fig.update_layout(margin=dict(l=UPSET_MARGIN_PX, r=UPSET_MARGIN_PX, t=50 if title else 20, b=20))
    fig.update_xaxes(visible=False, row=2, col=2)
    fig.update_xaxes(range=[-0.6, k - 0.4], row=2, col=2)  # tight: Plotly would pad the column axis
    fig.update_xaxes(showticklabels=False, showgrid=False, range=[-0.6, k - 0.4], row=1, col=2)
    fig.update_xaxes(range=[max(sizes, default=1) * 1.4, 0], showticklabels=False,  # reversed: bars grow left
                     showgrid=False, zeroline=False, row=2, col=1)
    fig.update_yaxes(title_text="Genes in intersection", showgrid=False, zeroline=False, row=1, col=2)
    fig.update_xaxes(showline=False, zeroline=False)  # no axis line under the bars; the y lines frame the names
    fig.update_yaxes(tickvals=list(range(m)), ticktext=names, autorange="reversed", showgrid=False,
                     zeroline=False, showticklabels=not hover, side="right",
                     tickfont=dict(color=pal.ink_secondary), row=2, col=1)
    if hover:  # annotations in place of the tick labels, since only those can show a tooltip
        for i, n in enumerate(names):
            fig.add_annotation(text=n, hovertext=hover.get(n), xref="x2 domain", yref="y2", x=1, y=i, xshift=14,
                               xanchor="left", yanchor="middle", showarrow=False,
                               font=dict(size=12, color=pal.ink_secondary))
    fig.update_yaxes(tickvals=list(range(m)), autorange="reversed", showgrid=False, zeroline=False,
                     showticklabels=False, row=2, col=2)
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


def _clip(text, n=30):
    """Shorten in the middle."""
    return text if len(text) <= n else text[:n // 2 - 1] + "…" + text[-(n - n // 2):]


def reference_scatter(df: pd.DataFrame, band, title, xlabel, what, colour_legend=None, shape_legend=None,
                      colour_title="", shape_title=""):
    """Each mapping one point: a number of genes (x; `what` names them in the tooltip, e.g. "gained") and how many
    of them are reference genes (y). The grey band is where chance puts y, the dashed line its middle.

    `df` needs run_id, name (hover and label), n, k (reference genes among the n), expected, enrichment, p, and
    hex / symbol from `labels.mapping_styles`, whose legends ({name: hex}, {name: symbol}) are drawn as on
    Compare's coverage plot. `band` is (n, lower, upper) from reference.chance_band.
    """
    pal = palette()
    neutral = pal.muted
    sig = (df["p"] < 0.05).to_numpy()
    fig = go.Figure()
    ns, lower, upper = band
    fig.add_trace(go.Scatter(x=ns, y=lower, mode="lines", line=dict(width=0, shape="hv"), hoverinfo="skip",
                             showlegend=False))
    fig.add_trace(go.Scatter(x=ns, y=upper, mode="lines", line=dict(width=1, shape="hv", color=neutral),
                             fill="tonexty", fillcolor="rgba(137,135,129,0.18)", hoverinfo="skip",
                             name="range of chance (90 %)"))
    rate = df["expected"].sum() / max(df["n"].sum(), 1)
    fig.add_trace(go.Scatter(x=[0, ns[-1]], y=[0, ns[-1] * rate], mode="lines", hoverinfo="skip",
                             line=dict(color=neutral, dash="dash", width=1.5), name="expected by chance"))
    hover = [f"<b>{n}</b><br>Genes {what}: {g:,.0f}<br>Reference genes: {k:,.0f}"
             f"<br>Expected by chance: {e:.1f}<br>Enrichment: {(f'{x:.1f}×' if x == x else '–')}"
             f"<br>p-value: {p:.2g}"
             for n, g, k, e, x, p in zip(df["name"], df["n"], df["k"], df["expected"], df["enrichment"], df["p"])]
    grouped_hover = {}
    for coordinate, item in zip(zip(df["n"], df["k"]), hover):
        grouped_hover.setdefault(coordinate, []).append(item)
    hover = ["<br><br>".join(grouped_hover[coordinate]) for coordinate in zip(df["n"], df["k"])]
    fig.add_trace(go.Scatter(
        x=df["n"], y=df["k"], mode="markers", showlegend=False, opacity=1,
        customdata=[[r] for r in df["run_id"]], hovertext=hover, hovertemplate="%{hovertext}<extra></extra>",
        marker=dict(symbol=df["symbol"], color=df["hex"], size=np.where(sig, 15, 12), opacity=1,
                    line=dict(width=1.5, color=df["hex"]))))
    for group, title_text, entries, colour in (("colour", colour_title, colour_legend, True),
                                               ("shape", shape_title, shape_legend, False)):
        for n, (name, value) in enumerate((entries or {}).items()):
            marker = dict(size=11, symbol="square", color=value) if colour else \
                dict(size=11, symbol=value, color=neutral, line=dict(width=1, color=neutral))
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", marker=marker, name=_clip(str(name), 40),
                                     legendgroup=group, legendgrouptitle_text=title_text if n == 0 else None))
    top = max(df["k"].max(), max(upper), 1)
    base_layout(fig, height=560, title=title)
    fig.update_layout(legend=dict(orientation="v", yanchor="top", y=1, xanchor="left", x=1.02,
                                  groupclick="toggleitem", tracegroupgap=14))
    fig.update_xaxes(title_text=xlabel,
                     range=[0, ns[-1]], zeroline=False)
    fig.update_yaxes(title_text="… of which reference genes", range=[-0.04 * top, top * 1.12], zeroline=False,
                     tickformat=",d", dtick=1 if top <= 8 else None)
    return fig


def heatmap(matrix: pd.DataFrame, title, zmin=0, zmax=1, diverging=False, fmt=".2f",
            colorbar_title="", square=False, clickable=False, max_side=None):
    """`square`: every cell is a square and the plot takes the width the page allows (at most `max_side` px
    of plot side, when given, for a smaller plot). The height is set
    for ~760 px of plot side (cells of 30-90 px), with room below for the slanted column names; Plotly
    shrinks the plot to the narrower of width and height, keeping the cells square.

    `clickable`: Streamlit cannot report clicks on a heatmap, so an invisible scatter trace with one point per
    cell lies on top (customdata = [row, column, value]); hovering and clicking land on the nearest cell centre
    wherever the pointer is. Nothing changes visually."""
    fig = go.Figure(go.Heatmap(
        z=matrix.to_numpy(), x=list(matrix.columns), y=list(matrix.index),
        zmin=zmin, zmax=zmax, zmid=0 if diverging else None,
        colorscale=div_scale() if diverging else seq_scale(),
        texttemplate="%{z:" + fmt + "}", xgap=2, ygap=2,
        colorbar=dict(title=colorbar_title, thickness=12),
        hovertemplate="%{y}<br>%{x}<br><b>%{z:" + fmt + "}</b><extra></extra>"))
    base_layout(fig, height=_grid_height(len(matrix), matrix.columns), title=title)
    fig.update_yaxes(autorange="reversed", showgrid=False)
    fig.update_xaxes(showgrid=False, tickangle=-35)
    if clickable:
        rows, cols = list(matrix.index), list(matrix.columns)
        fig.data[0].hoverinfo = "skip"
        fig.add_trace(go.Scatter(
            x=[c for _ in rows for c in cols], y=[r for r in rows for _ in cols], mode="markers",
            marker=dict(size=12, color="rgba(0,0,0,0)"), showlegend=False, meta=dict(overlay="heatmap"),
            customdata=[[i, j, float(matrix.iat[i, j])] for i in range(len(rows)) for j in range(len(cols))],
            hovertemplate="%{y}<br>%{x}<br><b>%{customdata[2]:" + fmt + "}</b><extra></extra>"))
        fig.update_layout(hoverdistance=-1)
    if square:
        # Plot side: the width a wide page leaves after the name margins (assumed page width 1500 px), at most
        # 90 px per cell. Plotly shrinks the plot to the real width if the page is narrower (cells stay square).
        n = max(len(matrix), 1)

        def label_px(labels, per_char):
            return max((len(re.sub(r"<[^>]+>", "", str(v))) for v in labels), default=0) * per_char

        left = label_px(matrix.index, 8.2 if any("monospace" in str(v) for v in matrix.index) else 6.5) + 36
        bottom = label_px(matrix.columns, 8.2 if any("monospace" in str(v) for v in matrix.columns) else 6.5) * 0.6 + 50
        side = min(n * 90, max(1500 - left - 140, 300), max_side or 10_000)
        cell = side / n
        fig.update_layout(height=int(side + bottom + 170))
        # constraintoward="top": when the width is the limit, the spare height ends up below the plot, not above it
        fig.update_yaxes(scaleanchor="x", constrain="domain", constraintoward="top")
        fig.update_xaxes(constrain="domain")
        # numbers only while they fit even on a ~1250 px page (cells of at least 26 px there)
        if min((1250 - left - 140) / n, cell) < 26:
            fig.data[0].texttemplate = None
        else:
            fig.update_traces(textfont=dict(size=11 if cell >= 45 else 9), selector=dict(type="heatmap"))
    return fig


def _grid_height(n_rows, col_labels, row_px=30, min_height=300):
    """Figure height giving every row row_px, plus room for column labels slanted at -35°."""
    longest = max((len(str(c)) for c in col_labels), default=0)
    label_room = min(320, 4.2 * longest)  # ~7 px per character, sin(35°) of it vertical
    return int(max(min_height, 130 + row_px * n_rows + label_room))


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
    hl = d[d["gene"].isin(highlight)]
    hl_color = pal.categorical[4]
    if len(hl):
        fig.add_trace(go.Scattergl(
            x=hl["x"], y=hl["y"], mode="markers", name="Highlighted",
            marker=dict(size=13, color=hl_color, symbol="diamond", line=dict(width=1.5, color=pal.ink)),
            customdata=hl[["symbol", "gene", "chr"]],
            hovertemplate="<b>%{customdata[0]}</b> (%{customdata[1]})<br>chr%{customdata[2]}"
                          "<br>−log10 p = %{y:.2f}<extra></extra>"))
    min_gap = 0.03 * (d["x"].max() - d["x"].min()) if len(d) else 0
    for _, r in _one_per_locus(sig[~sig["gene"].isin(highlight)], label_top, min_gap).iterrows():
        fig.add_annotation(x=r["x"], y=r["y"], text=r["symbol"], showarrow=True, arrowhead=0,
                           arrowcolor=pal.muted, ax=0, ay=-18, font=dict(size=10, color=pal.ink),
                           bgcolor=pal.surface, opacity=0.9)
    for _, r in hl.iterrows():
        fig.add_annotation(x=r["x"], y=r["y"], text=f"<b>{r['symbol']}</b>", showarrow=True,
                           arrowhead=0, arrowwidth=1.5, arrowcolor=hl_color, ax=0, ay=-34,
                           font=dict(size=12, color=pal.ink), bgcolor=pal.surface,
                           bordercolor=hl_color, borderwidth=2, borderpad=3)
    if threshold is not None:
        fig.add_hline(y=-np.log10(threshold), line=dict(color=pal.muted, dash="dash", width=1))
    centers = d.groupby("chr_rank")["x"].median()
    base_layout(fig, height=440, title=title)
    fig.update_xaxes(tickvals=centers.to_numpy(), ticktext=[CHROM_ORDER[i] for i in centers.index],
                     showgrid=False, title_text="Chromosome")
    fig.update_yaxes(title_text="−log10 p", rangemode="tozero")
    return fig


def _qq_band(n, level=0.95, points=200, draws=4000):
    """Pointwise band of the k-th smallest of n null p-values, which is Beta(k, n-k+1) distributed.

    Sampled with numpy at log-spaced ranks; returns expected, lower, upper
    as -log10 p, ordered by expected.
    """
    k = np.unique(np.geomspace(1, n, min(points, n)).round().astype(int))
    rng = np.random.default_rng(0)
    q = np.sort(rng.beta(k[:, None], n - k[:, None] + 1, size=(k.size, draws)), axis=1)
    lo, hi = q[:, int(draws * (1 - level) / 2)], q[:, int(draws * (1 + level) / 2) - 1]
    exp = -np.log10((k - 0.5) / n)
    return exp, -np.log10(hi), -np.log10(lo)


def qq(pvals: dict, lambdas: dict, title="QQ plot"):
    """Gene-level QQ plot with the null diagonal and its 95 % band; runs overlaid if several are given."""
    pal = palette()
    colors = {name: pal.categorical[i] for i, name in enumerate(pvals)}
    fig = go.Figure()
    n_max = max((p.dropna().size for p in pvals.values()), default=0)
    if n_max:
        exp, lo, hi = _qq_band(n_max)
        fig.add_trace(go.Scatter(x=exp, y=lo, mode="lines", hoverinfo="skip", showlegend=False,
                                 line=dict(color=pal.muted, dash="dot", width=1)))
        fig.add_trace(go.Scatter(x=exp, y=hi, mode="lines", hoverinfo="skip", name="95 % null band",
                                 line=dict(color=pal.muted, dash="dot", width=1)))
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
                    ["Significant in both", f"Only significant in {a}", f"Only significant in {b}"],
                    "Significant in neither")
    styles = {"Significant in neither": (pal.axis, 4), "Significant in both": (pal.categorical[0], 8),
              f"Only significant in {a}": (pal.categorical[1], 8),
              f"Only significant in {b}": (pal.categorical[2], 8)}
    fig = go.Figure()
    for name in ["Significant in neither", "Significant in both", f"Only significant in {a}",
                 f"Only significant in {b}"]:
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
    base_layout(fig, height=580, title=f"Top-k agreement with {ref}", hovermode="x unified")
    # The set names stand one under the other at the right of the plot, not in a row above it.
    fig.update_layout(legend=dict(orientation="v", yanchor="top", y=1, xanchor="left", x=1.02))
    fig.update_xaxes(title_text="k (top genes by p)", type="log", tickvals=sorted(used), showgrid=False)
    fig.update_yaxes(title_text="Shared top-k genes", tickformat=".0%", range=[0, 1.02])
    return fig


def snps_per_gene_box(df: pd.DataFrame, order, by_median=False):
    """One horizontal box per mapping, top to bottom in `order` (or by descending median)."""
    pal = palette()
    vals = {name: df.loc[df["label"] == name, "n_snps"].clip(lower=1) for name in order}
    if by_median:
        order = sorted(order, key=lambda n: -vals[n].median() if len(vals[n]) else 0)
    fig = go.Figure()
    for name in reversed(order):  # plotly stacks categories bottom-up
        fig.add_trace(go.Box(x=vals[name], y0=name, name=name, orientation="h", boxpoints=False,
                             marker_color=pal.categorical[0], line=dict(width=1.5),
                             showlegend=False))
    base_layout(fig, height=max(320, 140 + 34 * len(order)), title="SNPs per mapped gene")
    fig.update_xaxes(type="log", dtick=1, title_text="SNPs per gene (log)")
    fig.update_yaxes(automargin=True, showgrid=False, tickfont=dict(color=pal.ink_secondary))
    return fig


def gene_heatmap(df: pd.DataFrame, title):
    """df: rows = mapping label, columns = method, values = −log10 p."""
    fig = go.Figure(go.Heatmap(
        z=df.to_numpy(), x=list(df.columns), y=list(df.index), colorscale=seq_scale(),
        zmin=0, texttemplate="%{z:.1f}", xgap=2, ygap=2,
        colorbar=dict(title="−log10 p", thickness=12),
        hovertemplate="%{y}<br>%{x}<br><b>−log10 p = %{z:.2f}</b><extra></extra>"))
    base_layout(fig, height=_grid_height(len(df), df.columns, min_height=260), title=title)
    fig.update_yaxes(autorange="reversed", showgrid=False)
    fig.update_xaxes(showgrid=False)
    return fig


def z_box(zs: dict, title="Gene Z-score distributions"):
    """zs: set label -> Series of Z statistics, in display order. One horizontal box per set, so the names
    stand left of the boxes like in the bar charts instead of slanting under them."""
    pal = palette()
    fig = go.Figure()
    for name, vals in zs.items():
        fig.add_trace(go.Box(x=vals.to_numpy(), y0=name, name=name, orientation="h", boxpoints="outliers",
                             marker=dict(color=pal.categorical[0], size=3, opacity=0.5),
                             line=dict(width=1.5), showlegend=False, hoverinfo="x"))
    fig.add_vline(x=0, line=dict(color=pal.muted, dash="dash", width=1))
    base_layout(fig, height=max(560, 160 + 34 * len(zs)), title=title)
    fig.update_xaxes(title_text="Z statistic")
    fig.update_yaxes(autorange="reversed", showgrid=False)
    return fig


def coverage_scatter(df: pd.DataFrame, title, colour_legend=None, shape_legend=None,
                     colour_title="", shape_title=""):
    """Significant genes against coverage, one marker per set.

    df: label, full (hover name), coverage_mb, n_sig, n_genes, series, hex (marker colour), symbol,
    colour_key and shape_key (the legend entry each marker belongs to).
    Sets with the same `series` differ only in the positional window and are joined by a line in order of
    coverage. `colour_legend` ({name: hex}) and `shape_legend` ({name: symbol}) become two legend groups
    above the plot, so colour and shape each say one thing."""
    pal = palette()
    labelled = len(df) <= 6  # more labels collide; hover still names every point
    fig = go.Figure()
    for _, part in df.groupby("series", sort=False):
        if len(part) > 1:
            part = part.sort_values("coverage_mb")
            fig.add_trace(go.Scatter(x=part["coverage_mb"], y=part["n_sig"], mode="lines", hoverinfo="skip",
                                     line=dict(color=pal.axis, width=1.5), showlegend=False))
    # Each point trace carries its colour and shape entry in `meta`; the legend entries are empty traces with
    # their group in `meta`. A script on the page (coverage_highlight.js) turns a legend click into 50 % opacity
    # for the matching traces, instead of hiding them.
    for (colour_key, shape_key), part in df.groupby(["colour_key", "shape_key"], sort=False):
        fig.add_trace(go.Scatter(
            x=part["coverage_mb"], y=part["n_sig"], mode="markers+text" if labelled else "markers",
            text=part["label"], textposition="top center", textfont=dict(color=pal.ink_secondary, size=11),
            marker=dict(size=13, color=part["hex"], symbol=part["symbol"], line=dict(width=1, color=pal.ink)),
            customdata=np.column_stack([part["full"], part["n_genes"]]), cliponaxis=False, showlegend=False,
            meta=dict(colour=str(colour_key), shape=str(shape_key)),
            hovertemplate="<b>%{customdata[0]}</b><br>coverage %{x:,.0f} Mb<br>"
                          "significant %{y}<br>genes scored %{customdata[1]:,}<extra></extra>"))
    # Legend entries are empty traces: colours as squares, shapes as grey markers of that shape.
    for group, title_text, entries, colour in (("colour", colour_title, colour_legend, True),
                                               ("shape", shape_title, shape_legend, False)):
        for n, (name, value) in enumerate((entries or {}).items()):
            marker = dict(size=11, symbol="square", color=value) if colour else \
                dict(size=11, symbol=value, color=pal.muted, line=dict(width=1, color=pal.ink))
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", marker=marker, name=str(name),
                                     legendgroup=group, meta=dict(legend=group),
                                     legendgrouptitle_text=title_text if n == 0 else None))
    base_layout(fig, height=660, title=title)
    # Beside the plot, not above it: with many mappings the legend gets long and scrolls there.
    fig.update_layout(legend=dict(orientation="v", yanchor="top", y=1, xanchor="left", x=1.01,
                                  tracegroupgap=14,
                                  grouptitlefont=dict(color=pal.ink, size=12)))
    ticks = [m * 10 ** e for e in range(-1, 5) for m in (1, 2, 5)]
    lo, hi = df["coverage_mb"].min(), df["coverage_mb"].max()
    ticks = [t for t in ticks if lo / 2 <= t <= hi * 2]
    fig.update_xaxes(title_text="Genome covered by scored genes (Mb, log)", type="log",
                     tickvals=ticks, ticktext=[f"{t:,g}" for t in ticks])
    fig.update_yaxes(title_text="Significant genes", rangemode="tozero")
    return fig


def locus(gene: dict, exons: pd.DataFrame, snps: pd.DataFrame, neighbours: pd.DataFrame,
          spans, anchor_idx: int, title="", max_neighbours=8):
    """Locus plot of the SNPs a mapping assigns to one gene.

    An overview line spans every linked site, then each block (the gene's own and every
    far-away group of SNPs) gets a zoomed panel with the SNPs as −log10 p and a gene
    track with exons, strand, TSS and the promoter. Gaps between blocks are cut out.

    gene: symbol, start, end, strand; exons: start, end; snps: snp, pos, p (NaN if unknown);
    neighbours: symbol, start, end of the other genes on the chromosome;
    spans: (start, end) per block, in position order.
    """
    pal = palette()
    n = len(spans)
    widths = np.array([max(e - s, 1) for s, e in spans], dtype=float)
    widths = np.maximum(widths / widths.sum(), 0.12)
    widths[anchor_idx] = max(widths[anchor_idx], 0.3)  # the gene panel must stay readable
    widths /= widths.sum()
    specs = [[{"colspan": n}] + [None] * (n - 1), [{} for _ in range(n)], [{} for _ in range(n)]]
    fig = make_subplots(rows=3, cols=n, specs=specs, column_widths=list(widths),
                        row_heights=[0.16, 0.54, 0.30], horizontal_spacing=0.012, vertical_spacing=0.05)
    have_p = bool(snps["p"].notna().any())
    snps = snps.assign(y=_neglog(snps["p"].fillna(1.0)) if have_p else 0.0)
    prom = promoter(gene["start"], gene["end"], gene["strand"])
    tss_pos = tss(gene["start"], gene["end"], gene["strand"])
    shade = pal.sequential[4]

    # Overview: one continuous line over everything linked, blocks as thick segments.
    lo, hi = spans[0][0], spans[-1][1]
    fig.add_trace(go.Scatter(x=[lo / 1e6, hi / 1e6], y=[0, 0], mode="lines", hoverinfo="skip",
                             line=dict(color=pal.axis, width=2), showlegend=False), row=1, col=1)
    for i, (s, e) in enumerate(spans):
        col = pal.categorical[1] if i == anchor_idx else shade
        fig.add_trace(go.Scatter(
            x=[s / 1e6, e / 1e6], y=[0, 0], mode="lines+text", line=dict(color=col, width=10),
            text=[str(i + 1), ""], textposition="top center", textfont=dict(color=pal.ink_secondary),
            hovertemplate=f"block {i + 1}: {s:,}–{e:,} ({(e - s) / 1e3:,.1f} kb)<extra></extra>",
            showlegend=False), row=1, col=1)
    fig.add_trace(go.Scattergl(x=snps["pos"] / 1e6, y=[0] * len(snps), mode="markers", hoverinfo="skip",
                               marker=dict(symbol="line-ns-open", size=12, color=pal.muted),
                               showlegend=False), row=1, col=1)
    fig.update_yaxes(visible=False, range=[-1, 1.6], row=1, col=1)
    fig.update_xaxes(ticksuffix=" Mb", row=1, col=1)

    ymax = float(snps.loc[snps["p"].notna(), "y"].max()) if have_p else 1.0
    show_gw = have_p and ymax >= 5
    for i, (s, e) in enumerate(spans):
        c = i + 1
        part = snps[(snps["pos"] >= s) & (snps["pos"] <= e)]
        scored = part[part["p"].notna()] if have_p else part.iloc[0:0]
        unscored = part.drop(scored.index)
        if len(unscored):
            fig.add_trace(go.Scatter(
                x=unscored["pos"], y=[0] * len(unscored), mode="markers", showlegend=False,
                marker=dict(symbol="line-ns-open", size=9, color=pal.muted),
                customdata=unscored["snp"],
                hovertemplate="%{customdata}<br>not in the GWAS<extra></extra>" if have_p
                else "%{customdata}<extra></extra>"), row=2, col=c)
        if len(scored):
            fig.add_trace(go.Scatter(
                x=scored["pos"], y=scored["y"], mode="markers", showlegend=False,
                marker=dict(size=7, color=scored["y"], coloraxis="coloraxis",
                            line=dict(width=0.4, color=pal.surface)),
                customdata=np.c_[scored["snp"], scored["p"]],
                hovertemplate="%{customdata[0]}<br>p = %{customdata[1]:.2e}<extra></extra>"), row=2, col=c)
        if show_gw:
            fig.add_hline(y=-np.log10(GENOME_WIDE_P), line=dict(color=pal.muted, width=1, dash="dash"),
                          row=2, col=c)
        fig.update_xaxes(range=[s, e], showticklabels=False, row=2, col=c)
        fig.update_yaxes(range=[-0.4, max(ymax * 1.1, 1.5)] if have_p else [-1, 1],
                         visible=(c == 1 and have_p), title_text="−log10 p" if c == 1 and have_p else None,
                         row=2, col=c)

        # Gene track
        lane_y = {}
        near = neighbours[(neighbours["end"] >= s) & (neighbours["start"] <= e)
                          & (neighbours["symbol"] != gene["symbol"])].sort_values("start").head(max_neighbours)
        ln = lanes(list(zip(near["start"], near["end"])), pad=(e - s) * 0.03)
        top = 0
        for (_, g), lane in zip(near.iterrows(), ln):
            y = -(lane + 1)
            top = max(top, lane + 1)
            fig.add_trace(go.Scatter(
                x=[g["start"], g["end"], g["end"], g["start"], g["start"]],
                y=[y - .1, y - .1, y + .1, y + .1, y - .1], mode="lines", fill="toself",
                line=dict(color=pal.muted, width=1), fillcolor=pal.absent,
                hovertemplate=f"{g['symbol']}<extra></extra>", showlegend=False), row=3, col=c)
            shown = min(g["end"], e) - max(g["start"], s)
            if shown >= 0.08 * (e - s):  # a label on a sliver would only collide with its neighbours
                fig.add_annotation(x=(max(g["start"], s) + min(g["end"], e)) / 2, y=y - .35, text=g["symbol"],
                                   showarrow=False, font=dict(size=10, color=pal.ink_secondary),
                                   xref=f"x{_axis(n, 3, c)}", yref=f"y{_axis(n, 3, c)}")
        if gene["start"] <= e and gene["end"] >= s:
            gs, ge = gene["start"], gene["end"]
            fig.add_trace(go.Scatter(x=[gs, ge], y=[0, 0], mode="lines", hoverinfo="skip",
                                     line=dict(color=pal.categorical[1], width=2), showlegend=False),
                          row=3, col=c)
            ex = exons if len(exons) else pd.DataFrame({"start": [gs], "end": [ge]})
            xs, ys = [], []
            for _, r in ex.iterrows():
                xs += [r["start"], r["end"], r["end"], r["start"], r["start"], None]
                ys += [-.3, -.3, .3, .3, -.3, None]
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", hoverinfo="skip",
                                     line=dict(color=pal.categorical[1], width=1),
                                     fillcolor=pal.categorical[1], showlegend=False), row=3, col=c)
            arrows = np.linspace(gs, ge, 7)[1:-1]
            fig.add_trace(go.Scatter(
                x=arrows, y=[0] * len(arrows), mode="markers", hoverinfo="skip", showlegend=False,
                marker=dict(symbol="arrow-right" if gene["strand"] != "-" else "arrow-left", size=7,
                            color=pal.surface, line=dict(width=0.8, color=pal.categorical[1]))),
                row=3, col=c)
            fig.add_trace(go.Scatter(
                x=[tss_pos], y=[.6], mode="markers+text", text=["TSS"], textposition="top center",
                marker=dict(symbol="triangle-down", size=9, color=pal.ink),
                textfont=dict(size=10, color=pal.ink_secondary),
                hovertemplate=f"{gene['symbol']} TSS: {tss_pos:,}<extra></extra>", showlegend=False),
                row=3, col=c)
            fig.add_annotation(x=(max(gs, s) + min(ge, e)) / 2, y=-.55, text=f"<b>{gene['symbol']}</b>",
                               showarrow=False, font=dict(size=11, color=pal.ink),
                               xref=f"x{_axis(n, 3, c)}", yref=f"y{_axis(n, 3, c)}")
        if i == anchor_idx:
            for r in (2, 3):
                fig.add_vrect(x0=prom[0], x1=prom[1], fillcolor=pal.categorical[3], opacity=0.25,
                              line_width=0, row=r, col=c)
        fig.update_xaxes(range=[s, e], title_text=f"{i + 1}", tickformat=".4~s", nticks=2, tickangle=0,
                         row=3, col=c)
        fig.update_yaxes(visible=False, range=[-(top + 1) - .2, 1.6], row=3, col=c)

    base_layout(fig, height=620, title=f"{title} · chr{gene['chr']}")
    fig.update_layout(coloraxis=dict(colorscale=seq_scale(), cmin=0,
                                     colorbar=dict(title="−log10 p", thickness=10, len=0.5, y=0.55)),
                      showlegend=False)
    return fig


def _axis(ncols, row, col):
    """Plotly axis number of subplot (row, col) in a grid whose first row is one merged cell."""
    return (row - 1) * ncols + col - (ncols - 1) if row > 1 else 1
