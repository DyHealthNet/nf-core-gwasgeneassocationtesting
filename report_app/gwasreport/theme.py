"""Chart palette (validated reference palette) and a shared Plotly layout"""

from dataclasses import dataclass



@dataclass(frozen=True)
class Palette:
    surface: str
    ink: str
    ink_secondary: str
    muted: str
    grid: str
    axis: str
    categorical: tuple
    sequential: tuple
    diverging: tuple
    absent: str
    score: str  # neighbouring genes' score in the track plot


LIGHT = Palette(
    surface="#fcfcfb", ink="#0b0b0b", ink_secondary="#52514e", muted="#898781",
    grid="#e1e0d9", axis="#c3c2b7",
    categorical=("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                 "#e87ba4", "#008300", "#4a3aa7", "#e34948"),
    sequential=("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"),
    diverging=("#184f95", "#6da7ec", "#f0efec", "#ef8f8f", "#b32d2d"),
    absent="#e1e0d9",
    score="#b0307c",
)

# Scatter-like marks (dots overlapping in 2-D) stay CVD-safe for 3 series only
MAX_SCATTER_SERIES = 3
MAX_CATEGORICAL = len(LIGHT.categorical)


def palette() -> Palette:
    """Always the light palette: the app has no dark mode (forced in .streamlit/config.toml)"""
    return LIGHT


def color_map(levels, all_levels):
    """Fixed colour per entity: position in the full level list, never in the filtered one"""
    pal = palette().categorical
    order = {lvl: i for i, lvl in enumerate(sorted(all_levels, key=str))}
    return {lvl: pal[order[lvl] % len(pal)] for lvl in levels}


def seq_scale():
    seq = palette().sequential
    return [[i / (len(seq) - 1), c] for i, c in enumerate(seq)]


def div_scale():
    div = palette().diverging
    return [[i / (len(div) - 1), c] for i, c in enumerate(div)]


def base_layout(fig, height=420, title="", **kw):
    pal = palette()
    fig.update_layout(
        height=height,
        title=dict(text=title, x=0, xanchor="left", y=0.99, yanchor="top",
                   font=dict(color=pal.ink, size=15)),
        margin=dict(l=60, r=20, t=90 if title else 50, b=50),
        font=dict(family='system-ui, -apple-system, "Segoe UI", sans-serif', color=pal.ink_secondary, size=12),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        hoverlabel=dict(font_family='system-ui, -apple-system, "Segoe UI", sans-serif'),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="left", x=0),
        **kw,
    )
    fig.update_xaxes(gridcolor=pal.grid, linecolor=pal.axis, zerolinecolor=pal.axis,
                     tickfont=dict(color=pal.muted), automargin=True)
    fig.update_yaxes(gridcolor=pal.grid, linecolor=pal.axis, zerolinecolor=pal.axis,
                     tickfont=dict(color=pal.muted), automargin=True)
    return fig
