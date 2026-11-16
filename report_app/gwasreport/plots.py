"""Plotly figure builders. Colours come from gwasreport.theme only"""

import re

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .locus import GENOME_WIDE_P, SOURCES, chrom_key, lanes, tss, tss_ticks
from .labels import _mix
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
    click on either selects the intersection
    """
    pal = palette()
    k, m = len(inter), len(names)
    # The name gap between bars and matrix is interior, Plotly cannot size it: fixed width from the
    # longest name (px per character, see REPORT.md)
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

    # Membership matrix: one dot per (set, intersection), linked within a column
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
        fig.update_layout(annotations=list(fig.layout.annotations) + [
            dict(text=n, hovertext=hover.get(n), xref="x2 domain", yref="y2", x=1, y=i, xshift=14,
                 xanchor="left", yanchor="middle", showarrow=False, font=dict(size=12, color=pal.ink_secondary))
            for i, n in enumerate(names)])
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


def coverage_dots(df: pd.DataFrame, rows, panels, methods, colours, title, total, value="coverage",
                  axis_title="Matched reference genes significant", unit="%", chance_line=False, fade_below=0):
    """One measure of every method per mapping: one row per mapping (`rows`, plot labels top to bottom),
    one panel per GWAS (`panels`), one marker per method (`colours` {method: hex}), nudged up / down a little so
    equal values stay visible, on a grey bar from the lowest to the highest method of that row.
    df: gwas, method, row, k, n, name (full mapping name for the hover), coverage (%), precision (%), enrichment
    and the plotted `value` column; `unit` "%" or "×"; `chance_line`: dashed line at 1 (enrichment);
    `fade_below`: markers of runs with fewer significant genes are pale (a ratio of few genes is noisy)"""
    pal = palette()
    symbols = ["circle", "diamond", "square", "triangle-up", "triangle-down", "pentagon", "star", "hexagon"]
    fig = make_subplots(rows=1, cols=len(panels), shared_yaxes=True, horizontal_spacing=0.025,
                        subplot_titles=list(panels) if len(panels) > 1 else None)
    index = {r: i for i, r in enumerate(rows)}
    step = min(0.16, 0.6 / max(1, len(methods) - 1))
    fmt = ".1f" if unit == "%" else ".2f"
    for c, gwas in enumerate(panels, start=1):
        d = df[df["gwas"] == gwas]
        span = d.groupby("row")[value].agg(["min", "max"]).dropna()
        xs, ys = [], []
        for r, (lo, hi) in span.iterrows():
            xs += [lo, hi, None]
            ys += [index[r]] * 2 + [None]
        # opaque grey, so the row line does not show through
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=pal.axis, width=12), hoverinfo="skip",
                                 showlegend=False), row=1, col=c)
        for j, m in enumerate(methods):
            e = d[d["method"] == m]
            if e.empty:
                continue
            offset = (j - (len(methods) - 1) / 2) * step
            fig.add_trace(go.Scatter(
                x=e[value], y=[index[r] - offset for r in e["row"]], mode="markers", name=m,
                legendgroup=m, showlegend=c == 1,
                marker=dict(color=colours[m], symbol=symbols[j % len(symbols)], size=10,
                            opacity=np.where(e["n"] < fade_below, 0.35, 1.0),
                            line=dict(color=pal.surface, width=1)),
                customdata=np.column_stack([e["name"], e["k"].astype(int).astype(str), e["n"].astype(int).astype(str),
                                            [f"{v:.1f}" for v in e["enrichment"]], e["gwas"], e["method"],
                                            [f"{v:.1f}" for v in e["coverage"]],
                                            [f"{v:.1f}" if v == v else "–" for v in e["precision"]]]),
                hovertemplate=(f"<b>%{{fullData.name}}</b> · {gwas}<br>%{{customdata[0]}}<br>"
                               f"Coverage %{{customdata[6]}}% (%{{customdata[1]}} of {total} matched reference genes)<br>"
                               "Precision %{customdata[7]}% (%{customdata[1]} of %{customdata[2]} significant genes)<br>"
                               "Enrichment %{customdata[3]}× chance<extra></extra>")),
                row=1, col=c)
    row_px = 28 + 5 * max(0, len(methods) - 3)  # more room per row from 4 methods on, so markers stay in their row
    base_layout(fig, height=130 + row_px * len(rows), title=title)
    fig.update_layout(legend=dict(x=0.5, xanchor="center"))  # the methods centred over the panels
    top = df[value].max() if len(df) and df[value].notna().any() else 1
    if unit == "%":
        fig.update_xaxes(range=[0, min(100, max(top, 1) * 1.08 + 1)], ticksuffix="%", zeroline=False)
    else:
        fig.update_xaxes(range=[0, max(top, 1) * 1.08 + 0.1], ticksuffix="×", zeroline=False)
    if chance_line:
        fig.add_vline(x=1, line=dict(color=pal.muted, dash="dash", width=1), row="all", col="all")
    fig.update_xaxes(title_text=axis_title, row=1, col=(len(panels) + 1) // 2)
    # A very light line per row, so a marker far from the labels is still easy to place in its row
    fig.update_yaxes(tickvals=list(range(len(rows))), ticktext=list(rows), range=[len(rows) - 0.5, -0.5],
                     showgrid=True, gridcolor=pal.grid, gridwidth=0.5, zeroline=False)
    longest = max((len(re.sub(r"<[^>]+>", "", r)) for r in rows), default=0)
    if any("monospace" in r for r in rows):  # automargin mismeasures the monospace grid (see chart._grid_margins)
        fig.update_yaxes(automargin=False)
        fig.update_layout(margin=dict(l=int(longest * 8.2 + 36)))
    for a in fig.layout.annotations:  # the GWAS names over the panels
        a.font = dict(size=12, color=pal.ink)
    return fig


def _clip(text, n=30):
    """Shorten in the middle"""
    return text if len(text) <= n else text[:n // 2 - 1] + "…" + text[-(n - n // 2):]


def reference_scatter(df: pd.DataFrame, band, title, xlabel, what, colour_legend=None, shape_legend=None,
                      colour_title="", shape_title=""):
    """Each mapping one point: a number of genes (x; `what` names them in the tooltip, e.g. "gained") and how many
    of them are reference genes (y). The grey band is where chance puts y, the dashed line its middle.

    `df` needs run_id, name (hover and label), n, k (reference genes among the n), expected, enrichment, p, and
    hex / symbol from `labels.mapping_styles`, whose legends ({name: hex}, {name: symbol}) are drawn as on
    Compare's coverage plot. `band` is (n, lower, upper) from reference.chance_band, optionally with its legend
    label; the points' own p-values (tooltip) use each mapping's gene pool
    """
    pal = palette()
    neutral = pal.muted
    sig = (df["p"] < 0.05).to_numpy()
    fig = go.Figure()
    ns, lower, upper = band[:3]
    band_label = band[3] if len(band) > 3 else "range of chance (90 %)"
    fig.add_trace(go.Scatter(x=ns, y=lower, mode="lines", line=dict(width=0, shape="hv"), hoverinfo="skip",
                             showlegend=False))
    fig.add_trace(go.Scatter(x=ns, y=upper, mode="lines", line=dict(width=1, shape="hv", color=neutral),
                             fill="tonexty", fillcolor="rgba(137,135,129,0.18)", hoverinfo="skip",
                             name=band_label))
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
    wherever the pointer is. Nothing changes visually"""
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
        # Assumes a 1500 px page, at most 90 px per cell; Plotly shrinks it on narrower pages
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
    """Figure height giving every row row_px, plus room for column labels slanted at -35°"""
    longest = max((len(str(c)) for c in col_labels), default=0)
    label_room = min(320, 4.2 * longest)  # ~7 px per character, sin(35°) of it vertical
    return int(max(min_height, 130 + row_px * n_rows + label_room))


def _one_per_locus(hits: pd.DataFrame, n, min_gap):
    """The n strongest hits, skipping any hit closer than `min_gap` (plot x units) to a label"""
    picked = []
    for _, r in hits.sort_values("y", ascending=False).iterrows():
        if len(picked) >= n:
            break
        if all(abs(r["x"] - p["x"]) > min_gap for p in picked):
            picked.append(r)
    return pd.DataFrame(picked, columns=hits.columns)


def manhattan(df: pd.DataFrame, threshold=None, label_top=10, highlight=(), title=""):
    """Gene-level Manhattan plot. df: gene, symbol, chr, start, p, sig (bool)"""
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
    as -log10 p, ordered by expected
    """
    k = np.unique(np.geomspace(1, n, min(points, n)).round().astype(int))
    rng = np.random.default_rng(0)
    q = np.sort(rng.beta(k[:, None], n - k[:, None] + 1, size=(k.size, draws)), axis=1)
    lo, hi = q[:, int(draws * (1 - level) / 2)], q[:, int(draws * (1 + level) / 2) - 1]
    exp = -np.log10((k - 0.5) / n)
    return exp, -np.log10(hi), -np.log10(lo)


def qq(pvals: dict, lambdas: dict, title="QQ plot"):
    """Gene-level QQ plot with the null diagonal and its 95 % band; runs overlaid if several are given"""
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
    """df: index gene, columns a, b (Z), symbol. sig_a/sig_b: boolean Series on genes"""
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
    # The set names stand one under the other at the right of the plot, not in a row above it
    fig.update_layout(legend=dict(orientation="v", yanchor="top", y=1, xanchor="left", x=1.02))
    fig.update_xaxes(title_text="k (top genes by p)", type="log", tickvals=sorted(used), showgrid=False)
    fig.update_yaxes(title_text="Shared top-k genes", tickformat=".0%", range=[0, 1.02])
    return fig


def snps_per_gene_box(df: pd.DataFrame, order):
    """One horizontal box per mapping, top to bottom in `order`"""
    pal = palette()
    vals = {name: df.loc[df["label"] == name, "n_snps"].clip(lower=1) for name in order}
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
    """df: rows = mapping label, columns = method, values = −log10 p"""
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
    stand left of the boxes like in the bar charts instead of slanting under them"""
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
    above the plot, so colour and shape each say one thing"""
    pal = palette()
    labelled = len(df) <= 6  # more labels collide; hover still names every point
    fig = go.Figure()
    for _, part in df.groupby("series", sort=False):
        if len(part) > 1:
            part = part.sort_values("coverage_mb")
            fig.add_trace(go.Scatter(x=part["coverage_mb"], y=part["n_sig"], mode="lines", hoverinfo="skip",
                                     line=dict(color=pal.axis, width=1.5), showlegend=False))
    # `meta` is read by coverage_highlight.js: a legend click dims the traces instead of hiding them
    for (colour_key, shape_key), part in df.groupby(["colour_key", "shape_key"], sort=False):
        fig.add_trace(go.Scatter(
            x=part["coverage_mb"], y=part["n_sig"], mode="markers+text" if labelled else "markers",
            text=part["label"], textposition="top center", textfont=dict(color=pal.ink_secondary, size=11),
            marker=dict(size=13, color=part["hex"], symbol=part["symbol"], line=dict(width=1, color=pal.ink)),
            customdata=np.column_stack([part["full"], part["n_genes"]]), cliponaxis=False, showlegend=False,
            meta=dict(colour=str(colour_key), shape=str(shape_key)),
            hovertemplate="<b>%{customdata[0]}</b><br>coverage %{x:,.0f} Mb<br>"
                          "significant %{y}<br>genes scored %{customdata[1]:,}<extra></extra>"))
    # Legend entries are empty traces: colours as squares, shapes as grey markers of that shape
    for group, title_text, entries, colour in (("colour", colour_title, colour_legend, True),
                                               ("shape", shape_title, shape_legend, False)):
        for n, (name, value) in enumerate((entries or {}).items()):
            marker = dict(size=11, symbol="square", color=value) if colour else \
                dict(size=11, symbol=value, color=pal.muted, line=dict(width=1, color=pal.ink))
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", marker=marker, name=str(name),
                                     legendgroup=group, meta=dict(legend=group),
                                     legendgrouptitle_text=title_text if n == 0 else None))
    base_layout(fig, height=660, title=title)
    # Beside the plot, not above it: with many mappings the legend gets long and scrolls there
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


def _rects(intervals, y, half):
    """x, y of filled boxes (one polygon per interval, None-separated) for a fill="toself" trace"""
    xs, ys = [], []
    for s, e in intervals:
        xs += [s, e, e, s, s, None]
        ys += [y - half, y - half, y + half, y + half, y - half, None]
    return xs, ys


def locus_tracks(gene: dict, exons: pd.DataFrame, snps: pd.DataFrame,
                 neighbours: pd.DataFrame, spans, anchor_idx: int, sources, window=None, title="",
                 max_gene_lanes=3, plot_px=1100, p_cap=None, map_spans=(), map_snps=None):
    """Track plot of one gene under one mapping: zoomed panels above a minimap of the whole stretch.

    Each panel is one block (the gene's own and every far-away group of linked sites, on any chromosome;
    the gaps between blocks are cut out). Top: the linked SNPs as −log10 p, coloured by the extension that
    linked them (grey: the positional window only). Below: one lane per mapping source with a tick
    per SNP it linked, then the gene with its exons and
    positional window, other genes in grey. x is kb from the TSS on the gene's chromosome, Mb on others. The
    minimap has one part per chromosome, under that chromosome's panels, and marks where each panel comes from.

    spans: (chr, start, end) per panel, sorted by chromosome and position; gene["chr"] without "chr";
    snps: snp, chr, pos, p (NaN if not in the GWAS), source (bits of SOURCES; 0 or missing = not known);
    neighbours: symbol, chr, start, end of the other genes, optionally their p and z in the shown run (NaN: not
    scored); scored genes are filled grey to `pal.score` by −log10 p, fully from `p_cap` on;
    sources: the source bits to draw, bottom-up
    ([0] when the bundle does not say); window: (left, right) of the positional window or None;
    plot_px: about how wide the panels are drawn, to fit tick and gene labels to narrow panels;
    map_spans / map_snps: (chr, start, end) and SNPs of chromosomes drawn in the minimap only (no panel), as narrow
    parts beside the others; their SNPs are left out of the lanes
    """
    pal = palette()
    n = len(spans)
    gchr = str(gene["chr"])
    widths = np.array([max(e - s, 1) for _, s, e in spans], dtype=float)
    cis = np.array([c == gchr for c, _, _ in spans])
    if cis.any() and (~cis).any():
        widths[~cis] = widths[cis].mean()
    widths = np.maximum(widths / widths.sum(), min(0.12, 0.6 / n))
    widths[anchor_idx] = max(widths[anchor_idx], 0.3 if n < 12 else 0.18)  # the gene panel must stay readable
    widths /= widths.sum()
    spacing = min(0.012, 0.2 / max(n - 1, 1))
    tss_pos = tss(gene["start"], gene["end"], gene["strand"])
    groups = []  # [chr, first panel, number of panels]: one minimap part each
    for i, (c, _, _) in enumerate(spans):
        if groups and groups[-1][0] == c:
            groups[-1][2] += 1
        else:
            groups.append([c, i, 1])
    src_col = {0: pal.muted, 1: pal.muted, 2: pal.categorical[0], 4: pal.categorical[1], 8: pal.categorical[2]}
    several_col, gene_col = pal.categorical[6], pal.ink_secondary

    map_snps = map_snps if map_snps is not None and len(map_spans) else snps.iloc[:0]
    snps = pd.concat([snps.assign(_map=False), map_snps.assign(_map=True)], ignore_index=True)
    snps = snps.assign(source=snps["source"].fillna(0).astype(int) if "source" in snps else 0,
                       chr=snps["chr"].astype(str))
    same = (snps["chr"] == gchr).to_numpy()
    snps = snps.assign(where=np.where(same, ((snps["pos"] - tss_pos) / 1e3).map(lambda v: f"{v:+,.1f} kb from TSS"),
                                      "chr" + snps["chr"] + ":" + snps["pos"].map(lambda v: f"{v:,}")))
    ext = snps["source"] & 14
    # Dot class: the one extension that linked a SNP, 16 for several, 0 for the positional window only
    snps = snps.assign(cls=np.where((ext & (ext - 1)) > 0, 16, ext))
    every, snps = snps, snps[~snps["_map"]]  # every: all SNPs, for the minimap
    cls_col = {**src_col, 16: several_col}
    cls_name = {0: "positional only" if 0 not in sources else "mapped SNP", 2: "eQTL", 4: "Hi-C", 8: "TOM",
                16: "several extensions"}
    have_p = bool(snps["p"].notna().any())

    lane_y = {bit: 1.0 + i for i, bit in enumerate(sources)}
    counts = {bit: int(len(snps) if bit == 0 else ((snps["source"] & bit) > 0).sum()) for bit in sources}
    lane_text = {bit: f'<span style="color:{src_col[bit]}"><b>{SOURCES.get(bit, "Mapped SNPs")}</b></span>'
                      f" · {counts[bit]:,}" for bit in sources}

    near_by_panel = []
    for c, s, e in spans:
        near = neighbours[(neighbours["chr"].astype(str) == c) & (neighbours["end"] >= s) & (neighbours["start"] <= e)
                          & (neighbours["symbol"] != gene["symbol"])].sort_values("start")
        near = near.assign(lane=lanes(list(zip(near["start"], near["end"])), pad=(e - s) * 0.04))
        near_by_panel.append(near[near["lane"] < max_gene_lanes])
    n_gene_lanes = max([int(nb["lane"].max()) + 1 if len(nb) else 0 for nb in near_by_panel] + [0])
    y_lo = -0.75 - 0.6 * n_gene_lanes
    y_hi = max(lane_y.values()) + 0.5

    # Rows: p-values (when known), lanes + genes, minimap
    heights = ([200] if have_p else []) + [36 * (y_hi - y_lo) + 16, 46]
    gaps = ([10] if have_p else []) + [64]
    plot_h = sum(heights) + sum(gaps)
    R = len(heights)
    m = len(map_spans)
    mini_spec = []
    for _, first, k in groups:
        mini_spec += [{"colspan": k}] + [None] * (k - 1)
    specs = [[{} for _ in range(n)] + [None] * m for _ in range(R - 1)] + [mini_spec + [{}] * m]
    fig = make_subplots(rows=R, cols=n + m, specs=specs, column_widths=list(widths) + [0.01] * m,
                        horizontal_spacing=spacing, vertical_spacing=0.01)
    top = 1.0
    for r, h in enumerate(heights):
        dom = [top - h / plot_h, top]
        cols = range(1, n + 1) if r < R - 1 else [first + 1 for _, first, _ in groups] + list(range(n + 1, n + m + 1))
        for c in cols:
            fig.layout[fig.get_subplot(r + 1, c).yaxis.plotly_name].domain = [max(dom[0], 0), dom[1]]
        top = dom[0] - (gaps[r] / plot_h if r < len(gaps) else 0)
    p_row, lane_row = (1, 2) if have_p else (None, 1)
    ax = lambda r, c: "" if (r - 1) * n + c == 1 else str((r - 1) * n + c)  # axis suffix of subplot (r, c)
    # Minimap parts: (chr, first panel or None, number of panels, column), in chromosome order
    parts = sorted([(c, first, k, first + 1) for c, first, k in groups]
                   + [(c, None, 0, n + 1 + j) for j, (c, _, _) in enumerate(map_spans)], key=lambda t: chrom_key(t[0]))
    if m:
        total = 1 - spacing * (n - 1)
        x0 = 0.0
        for i in range(n):
            for r in range(1, R):
                fig.layout[fig.get_subplot(r, i + 1).xaxis.plotly_name].domain = [x0, x0 + widths[i] * total]
            x0 += widths[i] * total + spacing
        gap = 0.012
        narrow = min(0.06, 0.3 / m)
        room = 1 - narrow * m - gap * (len(parts) - 1)
        x0 = 0.0
        for c, first, k, col in parts:
            w = narrow if first is None else room * widths[first:first + k].sum()
            fig.layout[fig.get_subplot(R, col).xaxis.plotly_name].domain = [x0, min(x0 + w, 1)]
            x0 += w + gap

    def hover(df):
        ptxt = np.where(df["p"].notna(), df["p"].map(lambda v: f"p = {v:.2e}"), "not in the GWAS")
        via = df["source"].map(lambda m: ", ".join(v for b, v in SOURCES.items() if m & b) or "n/a")
        return (np.c_[df["snp"], ptxt, df["where"], via],
                "%{customdata[0]}<br>%{customdata[1]}<br>%{customdata[2]}"
                "<br>linked by %{customdata[3]}<extra></extra>")

    ymax = float(_neglog(snps["p"].dropna()).max()) if have_p else 1.0
    for i, (pc, s, e) in enumerate(spans):
        c = i + 1
        part = snps[(snps["chr"] == pc) & (snps["pos"] >= s) & (snps["pos"] <= e)]
        rows = [lane_row] + ([p_row] if have_p else [])
        if i == anchor_idx:
            for r in rows:
                fig.add_vrect(x0=gene["start"], x1=gene["end"], fillcolor=gene_col, opacity=0.06, line_width=0,
                              row=r, col=c)

        # −log10 p
        if have_p:
            scored = part[part["p"].notna()]
            for k in (0, 2, 4, 8, 16):
                sub = scored[scored["cls"] == k]
                if not len(sub):
                    continue
                cd, ht = hover(sub)
                fig.add_trace(go.Scatter(
                    x=sub["pos"], y=_neglog(sub["p"]), mode="markers", showlegend=False, customdata=cd,
                    hovertemplate=ht,
                    marker=dict(size=5 if k == 0 else 8, color=cls_col[k], opacity=0.55 if k == 0 else 1,
                                line=dict(width=0 if k == 0 else 0.6, color=pal.surface))), row=p_row, col=c)
            if ymax >= -np.log10(GENOME_WIDE_P) * 0.6:
                fig.add_hline(y=-np.log10(GENOME_WIDE_P), line=dict(color=pal.muted, width=1, dash="dash"),
                              row=p_row, col=c)
            fig.update_xaxes(range=[s, e], showticklabels=False, showline=True, mirror=True, linecolor=pal.axis,
                             fixedrange=True, row=p_row, col=c)
            fig.update_yaxes(range=[0, max(ymax * 1.08, 2)], showticklabels=c == 1, zeroline=False, showline=True,
                             fixedrange=True,
                             mirror=True, linecolor=pal.axis, title_text="−log10 p" if c == 1 else None,
                             row=p_row, col=c)

        # Lanes: one tick per linked SNP
        for bit, y in lane_y.items():
            sub = part if bit == 0 else part[(part["source"] & bit) > 0]
            if not len(sub):
                continue
            cd, ht = hover(sub)
            fig.add_trace(go.Scatter(
                x=sub["pos"], y=[y] * len(sub), mode="markers", showlegend=False, customdata=cd, hovertemplate=ht,
                marker=dict(symbol="line-ns", size=13, line=dict(width=1.2, color=src_col[bit]))),
                row=lane_row, col=c)

        # Gene track
        on_gene_chr = pc == gchr
        if on_gene_chr and window is not None and window[0] <= e and window[1] >= s \
                and window != (gene["start"], gene["end"]):
            xs, ys = _rects([window], 0, 0.12)
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=gene_col, opacity=0.18,
                                     line=dict(width=0), showlegend=False,
                                     hovertemplate=f"positional window {window[0]:,}–{window[1]:,}<extra></extra>"),
                          row=lane_row, col=c)
        if on_gene_chr and gene["start"] <= e and gene["end"] >= s:
            gs, ge = gene["start"], gene["end"]
            fig.add_trace(go.Scatter(x=[gs, ge], y=[0, 0], mode="lines", hoverinfo="skip",
                                     line=dict(color=gene_col, width=2), showlegend=False), row=lane_row, col=c)
            ex = exons if len(exons) else pd.DataFrame({"start": [gs], "end": [ge]})
            xs, ys = _rects(zip(ex["start"], ex["end"]), 0, 0.24)
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=gene_col,
                                     line=dict(color=gene_col, width=1), showlegend=False,
                                     hovertemplate=f"{gene['symbol']} {gs:,}–{ge:,} ({gene['strand']})"
                                                   "<extra></extra>"), row=lane_row, col=c)
            arrows = np.linspace(gs, ge, 7)[1:-1]
            fig.add_trace(go.Scatter(
                x=arrows, y=[0] * len(arrows), mode="markers", hoverinfo="skip", showlegend=False,
                marker=dict(symbol="arrow-right" if gene["strand"] != "-" else "arrow-left", size=7,
                            color=pal.surface, line=dict(width=0.8, color=gene_col))), row=lane_row, col=c)
            fig.add_trace(go.Scatter(
                x=[tss_pos], y=[0.45], mode="markers", marker=dict(symbol="triangle-down", size=8, color=pal.ink),
                hovertemplate=f"{gene['symbol']} TSS: {tss_pos:,}<extra></extra>", showlegend=False),
                row=lane_row, col=c)
        near = near_by_panel[i]
        if len(near):
            boxes = {}  # fill colour -> rectangles
            for _, g in near.iterrows():
                y = -0.75 - 0.6 * g["lane"]
                boxes.setdefault(_score_fill(g.get("p"), p_cap, pal), []).append((g["start"], g["end"], y))
                shown_px = (min(g["end"], e) - max(g["start"], s)) / (e - s) * widths[i] * plot_px
                if shown_px >= 6.5 * len(str(g["symbol"])):
                    fig.add_annotation(x=(max(g["start"], s) + min(g["end"], e)) / 2, y=y - 0.27,
                                       text=g["symbol"], showarrow=False,
                                       font=dict(size=10, color=pal.ink_secondary),
                                       xref=f"x{ax(lane_row, c)}", yref=f"y{ax(lane_row, c)}")
            for fill, rects in boxes.items():
                xs, ys = [], []
                for g0, g1, y in rects:
                    bx, by = _rects([(g0, g1)], y, 0.09)
                    xs += bx
                    ys += by
                fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=fill,
                                         line=dict(color=pal.muted, width=0.6), hoverinfo="skip", showlegend=False),
                              row=lane_row, col=c)
            fig.add_trace(go.Scatter(
                x=(near["start"].clip(lower=s) + near["end"].clip(upper=e)) / 2,
                y=-0.75 - 0.6 * near["lane"], mode="markers", marker=dict(size=1, opacity=0),
                text=[_score_hover(g) for _, g in near.iterrows()], hovertemplate="%{text}<extra></extra>",
                showlegend=False), row=lane_row, col=c)

        n_ticks = max(1, min(4, int(widths[i] * plot_px / 70)))
        if on_gene_chr:
            vals, text = tss_ticks(s, e, tss_pos, n=n_ticks)
        else:
            vals, _ = tss_ticks(s, e, 0, n=n_ticks)
            text = [f"{v / 1e6:,.{2 if e - s > 50_000 else 3}f}" for v in vals]
        if widths[i] * plot_px < 55 and i != anchor_idx:
            vals, text = [], []
        fig.update_xaxes(range=[s, e], tickvals=vals, ticktext=text, tickangle=0, showline=True, mirror=True,
                         linecolor=pal.axis, fixedrange=True, row=lane_row, col=c)
        order = sorted(lane_y, key=lane_y.get)
        fig.update_yaxes(range=[y_lo, y_hi], tickvals=[0, *[lane_y[b] for b in order]],
                         ticktext=[f"<b>{gene['symbol']}</b>", *[lane_text[b] for b in order]],
                         showticklabels=c == 1, showgrid=False, zeroline=False, showline=True, mirror=True,
                         linecolor=pal.axis, fixedrange=True, row=lane_row, col=c)
        for y in lane_y.values():
            fig.add_hline(y=y, line=dict(color=pal.grid, width=1), layer="below", row=lane_row, col=c)

    fig.add_annotation(text="kb from TSS" if len(groups) == 1 else "kb from TSS<br>other chr.: Mb", xref="paper", yref=f"y{ax(lane_row, 1)} domain", x=0, y=0, xshift=-8,
                       yshift=-6, xanchor="right", yanchor="top", showarrow=False, font=dict(size=11, color=pal.muted))

    # Minimap
    panel_bottom = fig.layout[f"yaxis{ax(lane_row, 1)}"].domain[0] - 26 / plot_h  # below the tick labels
    for c, first, k, col in parts:
        mine = spans[first:first + k] if first is not None else [next(t for t in map_spans if t[0] == c)]
        sub_ax = fig.get_subplot(R, col)
        lo, hi = mine[0][1], mine[-1][2]
        pad = max((hi - lo) * 0.01, 1)

        def add(trace, col=col):
            fig.add_trace(trace, row=R, col=col)

        add(go.Scatter(x=[lo, hi], y=[0, 0], mode="lines", line=dict(color=pal.axis, width=2), hoverinfo="skip",
                       showlegend=False))
        if first is not None:
            xs, ys = _rects([(s0, e0) for _, s0, e0 in mine], 0, 0.75)
            add(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=pal.sequential[0],
                           line=dict(color=pal.sequential[3], width=1), hoverinfo="skip", showlegend=False))
        add(go.Scatter(x=[(s0 + e0) / 2 for _, s0, e0 in mine], y=[0] * len(mine), mode="markers",
                       marker=dict(size=1, opacity=0), customdata=[[c, s0, e0, (e0 - s0) / 1e3] for _, s0, e0 in mine],
                       hovertemplate="chr%{customdata[0]}:%{customdata[1]:,}–%{customdata[2]:,}"
                                     " (%{customdata[3]:,.1f} kb)<extra></extra>", showlegend=False))
        if c == gchr:
            xs, ys = _rects([(gene["start"], gene["end"])], 0, 0.45)
            add(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=gene_col,
                           line=dict(color=gene_col, width=2), hoverinfo="skip", showlegend=False))
        on_c = every[every["chr"] == c]
        for kk in (0, 2, 4, 8, 16):
            sub = on_c[on_c["cls"] == kk]
            if len(sub):
                add(go.Scatter(x=sub["pos"], y=[0] * len(sub), mode="markers", hoverinfo="skip", showlegend=False,
                               marker=dict(symbol="line-ns", size=11, line=dict(width=1, color=cls_col[kk]))))
        mini = fig.layout[sub_ax.xaxis.plotly_name].domain
        part_px = (mini[1] - mini[0]) * plot_px
        if part_px > 160:
            mb = np.linspace(lo, hi, 7 if part_px > 400 else 5)[1:-1]
            mb_text = [f"{v / 1e6:,.2f} Mb" for v in mb]
        else:
            mb = [(lo + hi) / 2]
            mb_text = [f"{mb[0] / 1e6:,.{0 if hi - lo > 5e6 or part_px < 60 else 1}f}" + (" Mb" if part_px >= 60 else "")]
        fig.update_xaxes(range=[lo - pad, hi + pad], tickvals=mb, ticktext=mb_text, showgrid=False, fixedrange=True,
                         row=R, col=col)
        fig.add_annotation(text=f"<b>{'chr' if part_px >= 45 else ''}{c}</b>", x=0.5, y=0, xref=f"{sub_ax.xaxis.plotly_name.replace('axis', '')} domain",
                           yref=f"{sub_ax.yaxis.plotly_name.replace('axis', '')} domain", yshift=-24, yanchor="top",
                           showarrow=False, font=dict(size=12, color=pal.ink_secondary))
        fig.update_yaxes(visible=False, range=[-1, 1], fixedrange=True, row=R, col=col)
        mini_top = fig.layout[sub_ax.yaxis.plotly_name].domain[1]
        span_bp = (hi + pad) - (lo - pad)
        for j, (_, s0, e0) in enumerate(mine if first is not None else []):
            dom = fig.layout[f"xaxis{ax(lane_row, first + j + 1)}"].domain
            for x_mini, x_panel in ((s0, dom[0]), (e0, dom[1])):
                fig.add_shape(type="line", xref="paper", yref="paper",
                              x0=mini[0] + (x_mini - (lo - pad)) / span_bp * (mini[1] - mini[0]), y0=mini_top,
                              x1=x_panel, y1=panel_bottom, line=dict(color=pal.axis, width=1, dash="dot"))

    # Legend
    for k in (0, 2, 4, 8, 16):
        if (every["cls"] == k).any():
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=cls_name[k],
                                     marker=dict(size=9, color=cls_col[k])), row=1, col=1)
    if have_p and ymax >= -np.log10(GENOME_WIDE_P) * 0.6:
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name="p = 5e-8",
                                 line=dict(color=pal.muted, width=1, dash="dash")), row=1, col=1)
    if window is not None:
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name="positional window",
                                 marker=dict(size=11, symbol="square", color=gene_col, opacity=0.25)), row=1, col=1)
    if p_cap and any(len(nb) for nb in near_by_panel):
        mid = 10 ** -(p_cap / 2)
        for name, p in (("gene not scored / p ≈ 1", None), (f"gene p = {mid:.0e}", mid),
                        (f"gene p ≤ {10 ** -p_cap:.1e} (significant)", 10 ** -p_cap)):
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name,
                                     marker=dict(size=11, symbol="square", color=_score_fill(p, p_cap, pal),
                                                 line=dict(width=0.6, color=pal.muted))), row=1, col=1)

    names = [t.name for t in fig.data if t.name]
    rows, line = 1, 0
    for name in names:
        w = 40 + 7 * len(name)
        rows, line = (rows + 1, w) if line and line + w > 700 else (rows, line + w)
    legend_px = 22 * rows + 12
    base_layout(fig, height=int(plot_h + 140 + legend_px), title=title)
    fig.update_layout(legend=dict(orientation="h", y=1 + (legend_px + 6) / plot_h, yanchor="top", xanchor="left", x=0,
                                  font=dict(size=11)),
                      margin=dict(l=130, t=(90 if title else 50) + legend_px))
    return fig


SCORE_SHADES = 6  # grey plus five steps toward violet


def _score_fill(p, cap, pal):
    """Fill of a neighbouring gene: grey when unscored, else grey to violet by −log10 p (violet from `cap`)"""
    if p is None or pd.isna(p) or not cap:
        return pal.absent
    share = min(max(-np.log10(max(p, 1e-300)) / cap, 0.0), 1.0)
    return _mix(pal.score, pal.absent, round(share * (SCORE_SHADES - 1)) / (SCORE_SHADES - 1))


def _score_hover(g):
    if "p" not in g or pd.isna(g["p"]):
        return f"{g['symbol']}<br>not scored in this run"
    return f"{g['symbol']}<br>Z = {g['z']:.2f} · p = {g['p']:.2e}"


def gene_z_bars(df: pd.DataFrame, selected=None, title=""):
    """Z of one gene in every mapping of one GWAS and method: one bar per mapping, top to bottom.

    df: label, z, p, nsnps, significant, mapping_id; the selected mapping's bar is outlined
    """
    pal = palette()
    sig_col, other_col = pal.categorical[0], pal.sequential[1]
    col = np.where(df["significant"], sig_col, other_col)
    line_w = np.where(df["mapping_id"] == selected, 2.0, 0.0)
    fig = go.Figure(go.Bar(
        x=df["z"], y=df["label"], orientation="h", showlegend=False,
        marker=dict(color=col, line=dict(width=line_w, color=pal.ink)),
        meta={"hover": "keep"},
        customdata=np.c_[df["mapping_id"], df["p"], df["nsnps"]],
        hovertemplate="%{y}<br>Z = %{x:.2f} · p = %{customdata[1]:.2e}<br>%{customdata[2]} SNPs<extra></extra>"))
    fig.add_vline(x=0, line=dict(color=pal.axis, width=1))
    base_layout(fig, height=max(240, 60 + 30 * len(df)), title=title)
    fig.update_yaxes(autorange="reversed", showgrid=False, tickfont=dict(family="monospace"))
    fig.update_xaxes(title_text="Gene Z", zeroline=False)
    for name, c in (("significant", sig_col), ("not significant", other_col)):
        fig.add_trace(go.Bar(x=[None], y=[None], orientation="h", name=name, marker=dict(color=c)))
    fig.update_layout(bargap=0.3, showlegend=True,
                      legend=dict(orientation="h", x=0.5, xanchor="center", y=1, yanchor="bottom", font=dict(size=12)))
    return fig
