"""Mapping names for plots: parts coloured by source, optionally bold."""

import re

import streamlit as st

from .data import PARAM_DIMS
from .theme import palette

# Run columns that describe the mapping (as opposed to the GWAS and the method).
MAPPING_DIMS = ("mapping_type", "eqtl_tissue", "hic_file", *PARAM_DIMS)


def plain(text):
    return re.sub(r"<[^>]+>", "", text)


def colour_toggle():
    """Sidebar switch shared by every page that names mappings; returns whether it is on."""
    return st.sidebar.toggle("Colour mapping parts", value=True, key="map_color_parts",
                             help="Colour the parts of a mapping name by source: positional black, eQTL blue, "
                                  "Hi-C orange, TOM green.")


def style_mapping(text, colored, bold=False):
    """HTML for a Plotly label: 'U0D0 EQTL x HIC y TOM z' with each source's part coloured."""
    if colored:
        pal = palette()
        colors = {"pos": pal.ink, "EQTL": pal.categorical[0], "HIC": pal.categorical[1],
                  "TOM": pal.categorical[2]}
        parts = re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", text)
        text = " ".join(f'<span style="color:{colors.get(p.split(" ", 1)[0], colors["pos"])}">{p}</span>'
                        for p in parts)
    return f"<b>{text}</b>" if bold else text


SOURCE_TAG = {"EQTL": "eQTL", "HIC": "Hi-C", "TOM": "TOM"}


def source_parts(text):
    """{'EQTL': 'Brain Cortex', 'HIC': 'U0D0 Liver'}: what each source of a mapping name specifies."""
    out = {}
    for part in re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", text)[1:]:
        key, rest = part.split(" ", 1)
        out[key] = rest.replace("nMAGMA ", "").replace(" signifgenepairs", "")
    return out


def variant_colours(mapping_labels):
    """{(source, detail): colour} for every distinct eQTL / Hi-C / TOM setting among these mappings.

    Every source numbers its settings the same way: the first gets the palette's first colour (blue), the
    second the next, and so on. Which source a colour belongs to is told by the tag it colours."""
    pal = palette().categorical
    found = {}
    for label in mapping_labels:
        for key, detail in source_parts(label).items():
            found.setdefault(key, set()).add(detail)
    return {(key, detail): pal[j % len(pal)]
            for key in SOURCE_TAG for j, detail in enumerate(sorted(found.get(key, [])))}


# Extensions in the order degree sorting uses: eQTL first, since TOM builds on eQTL, then Hi-C, then TOM.
SOURCE_PRIORITY = {"EQTL": 0, "HIC": 1, "TOM": 2}


def visualisation_toggles():
    """The sidebar's "Visualisation" section: both display switches. Returns (colour parts, sort by degree)."""
    st.sidebar.header("Visualisation")
    return colour_toggle(), degree_toggle()


def degree_toggle():
    """Sidebar switch for how sets / mappings are ordered; returns whether degree sorting is on."""
    return st.sidebar.toggle("Sort by degree", value=True, key="sort_by_degree",
                             help="On (default, as on the Overview): positional only, then + eQTL, + Hi-C, "
                                  "+ eQTL + Hi-C, + eQTL + Hi-C + TOM; within each, by window size. "
                                  "Off: mappings without extensions first, then the rest alphabetically.")


_WINDOW = re.compile(r"^U(\d+)D(\d+)\b")
_SOURCE = re.compile(r"(?:^|\s)(EQTL|HIC|TOM)\s")


def order_key(mapping_label, degree):
    """Sort key of a mapping. With `degree` the Overview's order: by number of sources (the positional window
    counts as one), then which ones (positional, eQTL, Hi-C, TOM), then window size up / down, then the name."""
    if not degree:
        return (bool(source_parts(mapping_label)), (), -1, -1, "")
    window = _WINDOW.match(mapping_label)
    sources = set(_SOURCE.findall(mapping_label))
    has = (bool(window), "EQTL" in sources, "HIC" in sources, "TOM" in sources)
    up, down = (int(window.group(1)), int(window.group(2))) if window else (-1, -1)
    return (sum(has), tuple(not h for h in has), up, down, mapping_label)


NBSP = "\u00a0"


def grid_labels(rows):
    """Plot labels that line up as a grid: rows are lists of cells (text, colour or None), one cell per
    column, '' for a column the row has nothing in. Cells are padded to the column's widest text and shown
    in a monospace font, so the columns stay aligned in axis labels and legends, and every row keeps all
    its separators:  'MAGMA • U0D0 • eQTL • Hi-C •      • Cortex'."""
    widths = [max(len(r[c][0]) for r in rows) for c in range(len(rows[0]))] if rows else []
    out = []
    for r in rows:
        cells = []
        for (text, colour), w in zip(r, widths):
            pad = NBSP * (w - len(text))
            cells.append((f'<span style="color:{colour}">{text}</span>' if colour and text else text) + pad)
        out.append('<span style="font-family:monospace">' + f"{NBSP}\u2022{NBSP}".join(cells) + "</span>")
    return out


def variant_legend(colours, width=110):
    """Plotly-HTML legend saying which setting each colour stands for ('' when there is no source).

    One line per source (eQTL, Hi-C, TOM); a source with many settings continues on a further line once a
    line passes `width` characters, so nothing is cut off at the plot's edge. It becomes an annotation above
    the plot, so the PNG download and the fullscreen view carry it too."""
    lines = []
    for key, tag in SOURCE_TAG.items():
        rows, row, used = [], [], len(tag) + 1
        for (k, d), c in colours.items():
            if k != key:
                continue
            if row and used + len(d) + 3 > width:
                rows.append(row)
                row, used = [], len(tag) + 1
            row.append(f'<span style="color:{c}">\u25a0</span>{NBSP}{d}')
            used += len(d) + 3
        if row:
            rows.append(row)
        for n, items in enumerate(rows):
            lead = f"<b>{tag}</b>" if n == 0 else NBSP * (len(tag) + 1)  # later lines are indented to match
            lines.append(f"{lead}{NBSP}" + "  ".join(items))
    return "<br>".join(lines)


def legend_blocks(labels, colours=None):
    """HTML legend for a column beside a plot: per source (eQTL, Hi-C, TOM) a block with its name centred
    above one line per setting. labels: the mapping labels the plot shows; colours as in mapping_grid."""
    colours = colours or variant_colours(labels)
    used = {(k, d) for lbl in labels for k, d in source_parts(lbl).items()}
    blocks = []
    for key, tag in SOURCE_TAG.items():
        items = [f'<span style="color:{c}">\u25a0</span>{NBSP}{d}' for (k, d), c in colours.items()
                 if k == key and (k, d) in used]
        if items:
            blocks.append('<div style="margin-bottom:0.6rem">'
                          f'<div style="text-align:center"><b>{tag}</b></div>{"<br>".join(items)}</div>')
    return ('<div style="text-align:center"><div style="display:inline-block; text-align:left">'
            + "".join(blocks) + "</div></div>") if blocks else ""


def mapping_grid(labels, focus=None, colours=None, legend_width=110, positional_ink=False):
    """Mapping names for plots, as on the Mappings and Compare pages: the positional part plus coloured
    source tags in a monospace grid. Returns (names {id: plot label}, legend html, tooltips {plot label:
    full name}). labels: {id: mapping label}, in plot order; colours: variant_colours of a larger set, so a
    setting keeps its colour across plots (default: of these mappings). `focus` is drawn bold;
    legend_width: characters per legend line (narrow for a plot in a column)."""
    ids = list(labels)
    colours = colours or variant_colours(labels.values())
    src = {i: source_parts(labels[i]) for i in ids}
    tags = [k for k in SOURCE_TAG if any(k in src[i] for i in ids)]
    grid = [[(re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", labels[i])[0], palette().ink if positional_ink else None)]
            + [(SOURCE_TAG[k], colours[(k, src[i][k])]) if k in src[i] else ("", None) for k in tags]
            for i in ids]
    html = [f"<b>{h}</b>" if i == focus else h for i, h in zip(ids, grid_labels(grid))]
    names = dict(zip(ids, html))
    used = {(k, d) for i in ids for k, d in src[i].items()}
    legend = variant_legend({kd: c for kd, c in colours.items() if kd in used}, width=legend_width)
    return names, legend, {names[i]: full_name([], labels[i], []) for i in ids}


def full_name(lead, mapping, rest):
    """One-line hover text of a set: 'MAGMA · U0D0 · eQTL Brain Cortex · Hi-C U0D0 Liver · GWAS'."""
    parts = re.split(r"\s(?=(?:EQTL|HIC|TOM)\s)", mapping)
    return " \u00b7 ".join([*lead, parts[0], *(f"{SOURCE_TAG[k]} {d}" for k, d in source_parts(mapping).items()),
                           *rest])


def link_style(df, columns=("symbol", "gene")):
    """A Styler that shows the clickable columns in the link colour: the table grid draws only cell text
    colours (no underline, no HTML), and combining-character underlines come out as broken lines."""
    if df.size > 250_000:  # Pandas' Styler refuses (and is slow beyond) this many cells: plain table then
        return df
    colour = palette().categorical[0]
    return df.style.map(lambda _: f"color: {colour}", subset=list(columns))


_FILLED = ["circle", "triangle-up", "triangle-down", "diamond", "square", "pentagon", "star", "hexagon",
           "triangle-left", "triangle-right", "hexagram", "octagon"]
SYMBOLS = _FILLED + [f"{s}-open" for s in _FILLED]  # 24 distinct shapes before any repeats
EXTENSION, NOTHING = "Extension data", "Nothing"


def _mix(hex_colour, toward, share):
    """`hex_colour` with `share` of it kept and the rest taken from `toward` (a lighter or darker shade)."""
    a = [int(hex_colour[k:k + 2], 16) for k in (1, 3, 5)]
    b = [int(toward[k:k + 2], 16) for k in (1, 3, 5)]
    return "#" + "".join(f"{round(x * share + y * (1 - share)):02x}" for x, y in zip(a, b))


def mapping_styles(runs, varying, colour_by, shape_by, shade=False):
    """Marker colour and shape of every set (row of `runs`), plus the two legends.

    Any setting that differs between the sets (`varying`: {run column: label}, the label being what
    `colour_by` / `shape_by` name) can drive the colour (one hue per value) or the shape (one shape per
    value). "Extension data" is a shape choice of its own: one shape per distinct eQTL / Hi-C / TOM setting. With `shade`, the colour of a set is lighter for a small positional window and darker for a
    large one, within its hue."""
    pal = palette()
    extension = [" · ".join(f"{SOURCE_TAG[k]} {d}" for k, d in source_parts(m).items()) or "no extension"
                 for m in runs["mapping_label"]]
    window = (runs["pos_up"].fillna(0) + runs["pos_down"].fillna(0)).to_numpy()

    def keys(by):
        if by == EXTENSION:
            return extension
        dim = next((d for d, lbl in varying.items() if lbl == by), None)
        return [str(v) for v in runs[dim]] if dim else ["all"] * len(runs)

    colour_keys, shape_keys = keys(colour_by), keys(shape_by)
    names = sorted(set(colour_keys), key=lambda k: (k != "Positional", k))
    hue = {k: pal.categorical[i % len(pal.categorical)] for i, k in enumerate(names)}
    hexes = []
    for key, w in zip(colour_keys, window):
        base = hue[key]
        if shade:
            sizes = sorted({x for k, x in zip(colour_keys, window) if k == key})
            rank = sizes.index(w) / (len(sizes) - 1) if len(sizes) > 1 else 1
            base = _mix(base, pal.surface, 0.45 + 0.55 * rank)
        hexes.append(base)
    shapes = {k: SYMBOLS[i % len(SYMBOLS)] for i, k in enumerate(sorted(set(shape_keys),
                                                                         key=lambda k: (k != "no extension", k)))}
    return (hexes, [shapes[k] for k in shape_keys], colour_keys, shape_keys,
            hue if colour_by != NOTHING and len(hue) > 1 else None,
            shapes if shape_by != NOTHING and len(shapes) > 1 else None)
