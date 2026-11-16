"""One way to show a Plotly figure: a title row with download and fullscreen buttons, then the chart"""

import itertools
import re

import plotly.graph_objects as go
import streamlit as st

from .theme import palette

_ids = itertools.count()
# The hover toolbar is off: download and fullscreen live in the title row instead
CONFIG = {"displayModeBar": False}


def _plain(text):
    return re.sub(r"<[^>]+>", "", re.sub(r"<br\s*/?>", " · ", text or "")).strip()


def _top_margin(fig):
    """Top margin once the in-plot title (about 54px) is gone, with a row of room per legend line.

    The legend sits above the plot; long names wrap onto several rows, which would otherwise
    run into the data
    """
    names = [_plain(t.name) for t in fig.data if t.name and t.showlegend is not False]
    if fig.layout.legend.orientation == "v" or fig.layout.legend.yanchor == "top":
        names = []
    rows = -(-sum(len(n) + 10 for n in names) * 7 // 880) if len(names) > 1 else 0
    return max(40, (fig.layout.margin.t or 90) - 54) + 22 * max(0, rows - 1)


def _hover_names(fig, full):
    """Show each set's full description (`full`: label -> text) in the tooltips of the traces that name sets.

    Axis tick labels cannot have tooltips in Plotly, so the data marks carry them: bars, heatmap cells,
    boxes and lines"""
    for t in fig.data:
        if t.type == "bar" and t.orientation == "h" and t.y is not None and all(y in full for y in t.y):
            t.hovertext = [full[y] for y in t.y]
            if (t.meta or {}).get("hover") == "keep":
                t.hovertemplate = t.hovertemplate.replace("%{y}", "%{hovertext}")
            else:
                t.hovertemplate = "%{hovertext}<br><b>%{x}</b> genes<extra></extra>"
        elif t.type == "heatmap" and t.y is not None and all(v in full for v in [*t.x, *t.y]):
            t.text = [[f"{full[y]}<br>{full[x]}<br><b>{z:.2f}</b>" for x, z in zip(t.x, row)]
                      for y, row in zip(t.y, t.z)]
            t.hovertemplate = "%{text}<extra></extra>"
        elif t.type == "scatter" and (t.meta or {}).get("overlay") == "heatmap" \
                and all(str(v) in full for v in [*t.x, *t.y]):
            t.hovertext = [f"{full[y]}<br>{full[x]}<br><b>{cd[2]:.2f}</b>" for x, y, cd in zip(t.x, t.y, t.customdata)]
            t.hovertemplate = "%{hovertext}<extra></extra>"
        elif t.type == "box" and t.name in full:
            t.hovertemplate = (f"{full[t.name]}<br>median %{{median:.2f}}<br>"
                               "q1 %{q1:.2f} · q3 %{q3:.2f}<extra></extra>")
        elif t.name in full and t.hovertemplate:
            t.hovertemplate = t.hovertemplate.replace(t.name, full[t.name])


def _label_hover(fig, full):
    """Row labels that show the set's full description when hovered.

    Plotly has no tooltips on tick labels, but annotations do (`hovertext`), so for horizontal bars and
    heatmaps the left-hand tick labels are replaced by annotations drawn at the same place"""
    for t in fig.data:
        if t.type == "box" and t.orientation == "h":
            labels = [t.y0 for t in fig.data if t.type == "box"]
        elif t.type in ("bar", "heatmap") and t.y is not None and getattr(t, "orientation", "h") != "v":
            labels = list(t.y)
        else:
            continue
        if all(str(y) in full for y in labels):
            # the colour the tick labels had, so row and column labels match
            ink = fig.layout.yaxis.tickfont.color or palette().muted
            fig.update_yaxes(showticklabels=False)
            # one layout update: add_annotation copies all annotations per call
            fig.update_layout(annotations=list(fig.layout.annotations) + [
                dict(text=y, hovertext=full[y], xref="x domain", yref="y", x=0, y=y, xshift=-14,
                     xanchor="right", yanchor="middle", showarrow=False, font=dict(size=12, color=ink))
                for y in dict.fromkeys(labels)])
            return


def _grid_margins(fig):
    """Room for axis labels that are grid names (monospace, padded).

    Plotly's automargin measures a label in its default font and ignores the monospace span, so it leaves
    too little room. For those labels the margin is set from their length instead, at 8.2 px per
    character (7.2 in the usual fonts, with slack for wider fallbacks)"""
    ys, xs = [], []
    for t in fig.data:
        if t.type in ("bar", "heatmap") and t.y is not None and getattr(t, "orientation", "h") != "v":
            ys += [str(v) for v in t.y]
        if t.type == "heatmap" and t.x is not None:
            xs += [str(v) for v in t.x]
        if t.type == "box" and t.orientation == "h" and t.y0 is not None:
            ys.append(str(t.y0))
    longest = lambda labels: max((len(_plain(v)) for v in labels if "monospace" in v), default=0)
    if longest(ys):
        fig.update_yaxes(automargin=False)
        fig.update_layout(margin=dict(l=int(longest(ys) * 8.2 + 36)))
    if fig.layout.legend.orientation == "v":  # a legend at the right: room for its longest name
        names = [str(t.name) for t in fig.data if t.name and t.showlegend is not False and "monospace" in str(t.name)]
        if names:
            fig.update_layout(margin=dict(r=int(max(len(_plain(n)) for n in names) * 8.2 + 70)))
    if longest(xs):  # drawn at an angle: the height they need is the label's length times sin(angle)
        fig.update_xaxes(automargin=False)
        fig.update_layout(margin=dict(b=int(longest(xs) * 8.2 * 0.6 + 50)))


def _legend_room(fig, top):
    """A legend beside the plot must never scroll: if it is taller than the plot, white space is added
    below the plot (taller figure, same plot area) and the page scrolls instead"""
    if fig.layout.legend.orientation != "v":
        return
    entries = [t for t in fig.data if t.name and t.showlegend is not False]
    if not entries:
        return
    titles = sum(1 for t in entries if t.legendgrouptitle and t.legendgrouptitle.text)
    need = 21 * len(entries) + 26 * titles + 16
    height, bottom = fig.layout.height or 450, fig.layout.margin.b or 50
    extra = need - (height - top - bottom)
    fig.update_layout(legend=dict(maxheight=10000))
    if extra > 0:
        fig.update_layout(height=height + extra, margin=dict(b=bottom + extra))


def prepare(fig, legend="", hover=None, legend_right=False, legend_left=False):
    """The figure as `chart` shows it, and its top margin (also used to check layouts with kaleido)"""
    fig = go.Figure(fig)
    if hover:
        _hover_names(fig, hover)
        _label_hover(fig, hover)
    _grid_margins(fig)
    top = _top_margin(fig)
    if legend and legend_left:  # left of the row labels, centred on the plot's height
        labels = fig.layout.margin.l or 80
        wide = max(len(_plain(line)) for line in legend.split("<br>")) * 7 + 24  # ~7 px per character
        fig.add_annotation(text=legend, xref="paper", yref="paper", x=0, y=0.5, xshift=-labels, xanchor="right",
                           align="left", yanchor="middle", showarrow=False, font=dict(size=12, color=palette().ink))
        fig.update_layout(margin=dict(l=labels + wide))
        need = 18 * (legend.count("<br>") + 1) + 12
        bottom = fig.layout.margin.b or 50
        plot = (fig.layout.height or 450) - top - bottom
        if need > plot:  # a legend taller than the plot: more room below it, plot area unchanged
            fig.update_layout(height=(fig.layout.height or 450) + need - plot, margin=dict(b=bottom + need - plot))
    elif legend:  # the colour keys at the very top, above any trace legend; one line per row of text
        room = 18 * (legend.count("<br>") + 1) + 12
        fig.add_annotation(text=legend, xref="paper", yref="paper", x=1 if legend_right else 0.5, y=1,
                           yshift=top + room - 6, xanchor="right" if legend_right else "center",
                           align="left" if legend_right else "center",
                           yanchor="top", showarrow=False, font=dict(size=12))
        top += room
    _legend_room(fig, top)
    return fig, top


def chart(container, fig, filename=None, legend="", hover=None, legend_right=False, legend_left=False, **kwargs):
    """`container.plotly_chart(fig, **kwargs)` under a one-line header.

    The header holds the figure's title as real text (the in-plot title is removed) on the left and, on
    the right, a download button (PNG, rendered on click) and a fullscreen button (a large dialog).
    The PNG keeps the title and gets the theme's surface colour as background, so it reads on a white
    page or a slide. `legend` (colour keys) is centred over the plot area; with `legend_right` it ends at
    the plot's right edge and grows left over the axis labels instead (a narrow plot with long labels); with
    `legend_left` it stands left of the row labels, vertically centred, in full ink (black)
    """
    title = _plain(fig.layout.title.text) if fig.layout.title else ""
    fig, top = prepare(fig, legend, hover, legend_right, legend_left)
    name = filename or re.sub(r"\W+", "_", title).strip("_").lower() or "plot"
    bg = palette().surface
    n = next(_ids)

    def png():
        out = go.Figure(fig)
        out.update_layout(paper_bgcolor=bg, plot_bgcolor=bg)
        return out.to_image(format="png", scale=2)

    @st.dialog(title or "Plot", width="large")
    def fullscreen():
        big = go.Figure(fig)
        big.update_layout(title=dict(text=""), width=None, height=max(560, fig.layout.height or 0),
                          margin=dict(t=top))
        st.plotly_chart(big, width="stretch", config=CONFIG)

    shown = go.Figure(fig)
    shown.update_layout(title=dict(text=""), margin=dict(t=top))
    with container.container(horizontal=True, vertical_alignment="center",
                             horizontal_alignment="distribute" if title else "right"):
        if title:
            # An empty block as wide as the two buttons on the right keeps the title centred
            st.html('<div style="width:5.2rem"></div>')
            st.html(f'<div style="text-align:center;font-weight:600;font-size:1.05rem">{title}</div>')
        with st.container(horizontal=True, horizontal_alignment="right"):
            st.download_button("", data=png, file_name=f"{name}.png", mime="image/png", key=f"plot_dl_{n}",
                               icon=":material/download:", type="tertiary", help="Download as image")
            if st.button("", key=f"plot_fs_{n}", icon=":material/fullscreen:", type="tertiary",
                         help="Fullscreen"):
                fullscreen()
    return container.plotly_chart(shown, config=CONFIG, **kwargs)
