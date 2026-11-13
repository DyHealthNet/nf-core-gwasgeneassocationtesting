import io
import re
from functools import partial

import pandas as pd
import streamlit as st
from PIL import Image, ImageDraw, ImageFont

from gwasreport import order as ordering
from gwasreport.data import NA, flank_varies
from gwasreport.filters import multicheck
from gwasreport.stats import n_significant
from gwasreport.theme import LIGHT, palette

bundle = st.session_state["bundle"]
sig, _ = st.session_state["significance"]
runs = bundle.runs.copy()
runs["n_sig"] = n_significant(bundle, runs["run_id"], sig).reindex(runs["run_id"]).to_numpy()

st.title("GWAS gene association report")
st.caption(f"Pipeline {bundle.meta.get('pipeline_version', '?')} · data built {bundle.meta.get('created', '?')}")

c = st.columns(5)
c[0].metric("GWAS", runs["gwas"].nunique())
c[1].metric("Mappings", runs["mapping_id"].nunique())
c[2].metric("Methods", runs["method"].nunique())
c[3].metric("Runs", len(runs))
c[4].metric("Genes scored", bundle.scores["gene"].nunique())

st.subheader("All runs", anchor=False)
query = st.text_input("Filter runs", placeholder="e.g. PGC2 eQTL Cortex",
                      help="Every word must appear in the GWAS, method, mapping, mapping type or tissue.")
SEARCHED = ["run_id", "run_label", "gwas", "method_label", "mapping_type", "eqtl_tissue", "hic_file",
            "mapping_label"]


def _norm(text):
    # Labels write "Brain Cortex" where tissues say "Brain_Cortex"; match either spelling.
    return text.lower().replace("_", " ")


haystack = runs[[c for c in SEARCHED if c in runs]].astype(str).agg(" | ".join, axis=1).map(_norm)
keep = pd.Series(True, index=runs.index)
for token in query.split():
    keep &= haystack.str.contains(_norm(token), regex=False)
view = ordering.sort_runs(bundle, runs[keep], ("gwas", "mapping", "method"))
cols = ["run_id", "gwas", "method_label", "mapping_type", "eqtl_tissue", "hic_file", "mapping_label",
        "n_genes", "n_sig", "n_bonf", "lambda_gc", "min_p"]
st.dataframe(view[cols], hide_index=True, width="stretch", column_config={
    "method_label": "method", "n_sig": st.column_config.NumberColumn("significant (current rule)"),
    "n_bonf": st.column_config.NumberColumn("Bonferroni 0.05"),
    "lambda_gc": st.column_config.NumberColumn("λ GC", format="%.2f"),
    "min_p": st.column_config.NumberColumn("min p", format="%.2e"),
})
if query.strip():
    st.caption(f"{len(view)} of {len(runs)} runs match.")

st.subheader("Significant genes per run", anchor=False)
st.caption(f"Rule: {sig.describe()}. Change it in the sidebar.")
SOURCES = {"pos": "Pos", "eqtl": "eQTL", "hic": "Hi-C", "tom": "TOM"}
pal = palette()
src_color = dict(zip(SOURCES, pal.categorical))


def _tidy(text):
    return str(text).replace("_", " ").replace("nMAGMA ", "").replace(" signifgenepairs", "").strip()


show_flank = flank_varies(bundle.runs)  # the Hi-C flank is only named when mappings differ in it


def mapping_info(r):
    """Which sources a mapping uses, and a short name. (The order comes from gwasreport.order.)"""
    has = {"pos": pd.notna(r.pos_up), "eqtl": r.eqtl_tissue != NA, "hic": r.hic_file != NA,
           "tom": r.tom_expr != NA and pd.notna(r.tom_expr)}
    parts = []
    if has["pos"]:
        parts.append(f"Pos U{int(r.pos_up / 1000)}D{int(r.pos_down / 1000)}")
    if has["eqtl"]:
        parts.append("eQTL " + _tidy(r.eqtl_tissue))
    if has["hic"]:
        flank = re.search(r"\bHIC (U\d+D\d+) ", str(r.mapping_label))
        win = f" {flank.group(1)}" if show_flank and flank else ""
        parts.append("Hi-C " + _tidy(str(r.hic_file).replace("_hic", "").replace("hic_", "")) + win)
    if has["tom"]:
        parts.append("TOM " + _tidy(r.tom_expr))
    return has, " · ".join(parts) or "unmapped", None


def _open_compare(mapping_runs):
    """Compare view with every run of one mapping (all methods) on one GWAS."""
    dims = bundle.varying_dims
    first = mapping_runs.iloc[0]
    for d in dims:  # everything fixed to this mapping and GWAS; all its methods stay selected
        st.session_state[f"cmp_{d}"] = (sorted(mapping_runs[d].unique()) if d == "method_label"
                                        else [first[d]])
        st.session_state.pop(f"cmp_{d}__opts", None)
    st.session_state["cmp_confirmed"] = tuple(mapping_runs["run_id"])  # the choice is already made here
    st.switch_page("views/compare.py")


def _text_on(hex_bg):
    r, g, b = (int(hex_bg[i:i + 2], 16) for i in (1, 3, 5))
    return "#0b0b0b" if 0.299 * r + 0.587 * g + 0.114 * b > 140 else "#ffffff"


def _cell(html, bg=None, align="center"):
    style = f"text-align:{align};padding:1px 4px;border-radius:4px;line-height:1.4;"
    if bg:
        style += f"background:{bg};color:{_text_on(bg)};"
    return f'<div style="{style}white-space:nowrap;overflow:hidden;text-overflow:ellipsis">{html}</div>'


def _dots(has):
    return '<div class="ov-dots">' + "".join(
        f'<span style="color:{src_color[k] if has[k] else pal.absent}">{"●" if has[k] else "·"}</span>'
        for k in SOURCES) + "</div>"


def _head_filters():
    # Pure-CSS toggles (checkbox + :has below): highlighting needs no Streamlit rerun, so it is instant.
    return '<div class="ov-dots">' + "".join(
        f'<label class="ov-hl"><input type="checkbox" class="hl-{k}"><span style="--c:{src_color[k]};'
        f'--t:{_text_on(src_color[k])}" title="Highlight runs that use {v}">{v}</span></label>'
        for k, v in SOURCES.items()) + "</div>"


_dim_rules = "\n".join(
    f'[class*="st-key-ovgrid_"]:has(input.hl-{k}:checked) [class*="-no{k}-"] {{ opacity: 0.28; }}' for k in SOURCES)
# Sizes in rem, taken from the content so nothing wraps or gets clipped: all filter buttons are as wide as the
# longest source label, all method columns as wide as the longest method header, and the grid as wide as the
# longest mapping name plus those. It is centred; on narrow screens the name column shrinks (with "…").
BTN_W = 2.6
DOTS_W = BTN_W * len(SOURCES)
ACT_W = 1.9  # the two row actions (open in Mappings, compare), shown while hovering a row
n_methods = runs["method_label"].nunique()
METHOD_W = min(6.5, max(4.0, runs["method_label"].str.len().max() * 0.52 + 1.0))
# Measured, not guessed per character: the longest name at the button font size (0.9rem = 14.4px) plus padding.
_font = ImageFont.load_default(size=15)
NAME_W = max(_font.getlength(mapping_info(r)[1]) for r in runs.drop_duplicates("mapping_id").itertuples()) / 16 + 1.4
NAME_MIN = min(NAME_W, 12.0)
GRID_W = DOTS_W + NAME_W + METHOD_W * n_methods + 2 * ACT_W + 0.1 * (n_methods + 3)
_COL = '[class*="st-key-ovgrid_"] [data-testid="stHorizontalBlock"] > [data-testid="stColumn"]'
st.html(f"""<style>
.ov-dots {{ display: grid; grid-template-columns: repeat({len(SOURCES)}, 1fr); text-align: center;
           line-height: 1.5; font-size: 1.1em; }}
.ov-hl input {{ position: absolute; opacity: 0; pointer-events: none; }}
.ov-hl span {{ display: block; font-size: 0.7rem; line-height: 1.25; padding: 0; margin: 0 1px; overflow: hidden; cursor: pointer;
              user-select: none; border: 1px solid rgba(128,128,128,.45); border-radius: 4px; }}
.ov-hl span:hover {{ border-color: var(--c); }}
.ov-hl input:checked + span {{ background: var(--c); color: var(--t); border-color: var(--c); }}
[class*="st-key-ovgrid_"] {{ width: 100%; max-width: {GRID_W}rem; margin: 0 auto; overflow-x: auto; }}
[class*="st-key-ovgrid_"] [data-testid="stHorizontalBlock"] {{ flex-wrap: nowrap !important; }}
{_COL} {{ min-width: 0 !important; }}
.ov-head div {{ white-space: normal !important; overflow-wrap: anywhere; line-height: 1.15 !important; }}
[class*="st-key-ovgrid_"], [class*="st-key-ovrow-"] {{ gap: 0.1rem !important; row-gap: 0.1rem !important; }}
[class*="st-key-ovgrid_"] [data-testid="stHorizontalBlock"] {{ gap: 0.1rem !important; }}
[class*="st-key-ovgrid_"] [data-testid="stElementContainer"] {{ margin: 0 !important; padding: 0 !important; }}
{_COL}:nth-child(1) {{ flex: 0 0 {DOTS_W}rem !important; width: {DOTS_W}rem !important; }}
{_COL}:nth-child(2) {{ flex: 0 1 {NAME_W}rem !important; width: {NAME_W}rem !important;
                       min-width: {NAME_MIN}rem !important; }}
{_COL}:nth-child(n+3) {{ flex: 0 0 {METHOD_W}rem !important; width: {METHOD_W}rem !important; }}
[class*="st-key-ovrow-"]:hover {{ background: rgba(128,128,128,.18); border-radius: 4px; }}
[class*="st-key-ovrow-"] button {{ min-height: 1.6rem; padding: 0 0.25rem; width: 100%; justify-content: flex-start; }}
[class*="st-key-ovnum_"] button {{ justify-content: center; border-radius: 4px; }}
[class*="st-key-ovnum_"] button:hover {{ box-shadow: inset 0 0 0 2px rgba(0,0,0,.45); filter: none; }}
[class*="st-key-ovnum_"] button p {{ text-align: center; background: none !important; color: inherit !important; }}
[class*="st-key-ovact_"] button {{ justify-content: center; }}
[class*="st-key-ovrow-"] button p {{ font-size: 0.9rem; text-align: left; white-space: nowrap; overflow: hidden;
                                    text-overflow: ellipsis; }}
{_dim_rules}
</style>""")
# The filter checkboxes exist once per GWAS tab; mirror them so a filter set in one tab holds in all of them.
st.html("""<script>
(function () {
  if (window.__ovHlSync) return;
  window.__ovHlSync = true;
  const state = {};
  const apply = () => document.querySelectorAll(".ov-hl input").forEach((i) => {
    if (i.className in state && i.checked !== state[i.className]) i.checked = state[i.className];
  });
  document.addEventListener("change", (e) => {
    if (!e.target.matches || !e.target.matches(".ov-hl input")) return;
    state[e.target.className] = e.target.checked;
    apply();
  });
  let queued = false;
  new MutationObserver(() => {
    if (queued) return;
    queued = true;
    requestAnimationFrame(() => { queued = false; apply(); });
  }).observe(document.body, { childList: true, subtree: true });
})();
</script>""", unsafe_allow_javascript=True)
st.caption("Click a source in the header to highlight the runs that use it; runs missing a selected source are "
           "dimmed. **Pos** = positional window (U/D = kb up-/downstream of the gene), **eQTL** = tissue eQTL "
           "SNPs, **Hi-C** = Hi-C contacts of the tissue (H-MAGMA style), **TOM** = genes linked through a "
           "co-expression network. Click a mapping name to open its runs in Gene scores. Rows follow the "
           "global order of the sidebar, or the 'Order' choice above the tables.")

def _png(gwas, mat, order, info, top):
    """The table of one GWAS tab as an image (light colours, so it reads on any page)."""
    S, pad, row_h, gap = 2, 14, 26, 3
    font, small = ImageFont.load_default(size=13 * S), ImageFont.load_default(size=11 * S)
    src = dict(zip(SOURCES, LIGHT.categorical))
    names = [info[m][1] for m in order]
    methods = list(mat.columns)
    w_src, w_name = 46, int(max(font.getlength(n) for n in names + ["Mapping"]) / S) + 16
    w_m = [int(max(font.getlength(c), font.getlength("00000")) / S) + 24 for c in methods]
    width = pad * 2 + w_src * len(SOURCES) + w_name + sum(w_m) + gap * (len(methods) + 1)
    head_h = 62
    height = pad * 2 + head_h + row_h * (len(order) + 1)
    img = Image.new("RGB", (width * S, height * S), "#ffffff")
    d = ImageDraw.Draw(img)

    def text(x, y, t, f=font, fill="#1a1a1a", anchor="lm"):
        d.text((x * S, y * S), t, font=f, fill=fill, anchor=anchor)

    text(width / 2, pad + 14, "Significant genes per run", ImageFont.load_default(size=22 * S), anchor="mm")
    text(width / 2, pad + 40, f"{gwas} · {sig.describe()}", small, "#666666", "mm")
    y = pad + head_h - 4
    x0 = pad
    for k, label in enumerate(SOURCES.values()):
        text(x0 + w_src * k + w_src / 2, y + row_h / 2, label, small, "#555555", "mm")
    text(x0 + w_src * len(SOURCES) + 4, y + row_h / 2, "Mapping")
    xm = x0 + w_src * len(SOURCES) + w_name
    for c, w in zip(methods, w_m):
        text(xm + w / 2, y + row_h / 2, c, anchor="mm")
        xm += w + gap
    for m in order:
        y += row_h
        has, name, _ = info[m]
        cy = y + row_h / 2
        for k, key in enumerate(SOURCES):
            cx = x0 + w_src * k + w_src / 2
            r = 5 if has[key] else 1.5
            d.ellipse([(cx - r) * S, (cy - r) * S, (cx + r) * S, (cy + r) * S],
                      fill=src[key] if has[key] else LIGHT.absent)
        text(x0 + w_src * len(SOURCES) + 4, cy, name)
        xm = x0 + w_src * len(SOURCES) + w_name
        for c, w in zip(methods, w_m):
            v = mat.loc[m, c]
            shade = LIGHT.absent if pd.isna(v) else LIGHT.sequential[round(v / top * (len(LIGHT.sequential) - 1))]
            d.rounded_rectangle([xm * S, (y + 1) * S, (xm + w) * S, (y + row_h - 1) * S], radius=4 * S, fill=shade)
            text(xm + w / 2, cy, "–" if pd.isna(v) else f"{int(v)}", fill=_text_on(shade), anchor="mm")
            xm += w + gap
    buf = io.BytesIO()
    img.save(buf, "PNG")
    return buf.getvalue()


all_methods = ordering.methods(runs["method_label"])
shown = multicheck("Methods shown", all_methods, default=all_methods, key="ov_methods",
                    help="Remove a method to drop its column from the tables and the image.")
if not shown:
    st.info("No method selected, showing all.")
    shown = all_methods
MEAN = "Significant genes (mean over the methods shown)"
row_order = ordering.order_choice(st, "ov_order", [MEAN, *(f"Significant genes · {m}" for m in shown)],
                                  help="Global: the sidebar's order. Otherwise by the number of significant genes, "
                                       "most first, in one method or on average over the methods shown.")

gwas_list = ordering.gwas(bundle, runs["gwas"])
for ti, (tab, gwas) in enumerate(zip(st.tabs(gwas_list), gwas_list)):
    sub = runs[runs["gwas"] == gwas]
    mat = sub.pivot_table(index="mapping_id", columns="method_label", values="n_sig", aggfunc="first")
    info = {r.mapping_id: mapping_info(r) for r in sub.drop_duplicates("mapping_id").itertuples()}
    mat = mat[[c for c in shown if c in mat.columns]]
    metrics = {MEAN: mat.mean(axis=1).to_dict(), **{f"Significant genes · {m}": mat[m].to_dict() for m in mat}}
    order = ordering.apply_order(row_order, ordering.sort_ids(bundle, mat.index), metrics)
    top = max(1.0, float(mat.max().max()))
    widths = [1] * (4 + len(mat.columns))  # real widths come from the CSS above
    shades = []  # one colour rule per number button, emitted after the loop
    with tab, st.container(horizontal=True, horizontal_alignment="right"):
        st.download_button("Download image", data=partial(_png, gwas, mat, order, info, top),
                           file_name=f"significant_genes_{gwas}.png", mime="image/png",
                           key=f"ov_png_{ti}", icon=":material/download:", type="tertiary",
                           help="This table as a PNG (the current method selection; highlights are not included)")
    with tab, st.container(key=f"ovgrid_{ti}", gap="xxsmall"):
        head = st.columns(widths, gap="xxsmall", vertical_alignment="center")
        head[0].html(_head_filters())
        head[1].html(_cell("<b>Mapping</b>", align="left"))
        for col, name in zip(head[2:], mat.columns):
            col.html(f'<div class="ov-head" title="{name}">{_cell(f"<b>{name}</b>")}</div>')
        for i, m in enumerate(order):
            has, name, _ = info[m]
            # The key's "-no<source>-" tokens are what the CSS above dims on.
            flags = "".join(f"no{k}-" for k in SOURCES if not has[k])
            with st.container(key=f"ovrow-{ti}-{i}-{flags}"):
                cols = st.columns(widths, gap="xxsmall", vertical_alignment="center")
                cols[0].html(_dots(has))
                cols[1].html(_cell(name, align="left"))
                with cols[-2].container(key=f"ovact_map_{ti}_{i}"):
                    if st.button("", icon=":material/account_tree:", key=f"ov_map_{ti}_{m}", type="tertiary",
                                 help="Open mapping"):
                        st.session_state["map_focus"] = m
                        st.switch_page("views/mappings.py")
                with cols[-1].container(key=f"ovact_cmp_{ti}_{i}"):
                    if st.button("", icon=":material/join_inner:", key=f"ov_cmp_{ti}_{m}", type="tertiary",
                                 help="Compare runs"):
                        _open_compare(sub[sub["mapping_id"] == m])
                for j, (col, method) in enumerate(zip(cols[2:], mat.columns)):
                    v = mat.loc[m, method]
                    if pd.isna(v):
                        col.html(_cell("–", pal.absent))
                        continue
                    # A number is a button: it opens Gene scores with just that method's run.
                    shade = pal.sequential[round(v / top * (len(pal.sequential) - 1))]
                    shades.append(f'.st-key-ovnum_{ti}_{i}_{j} button '
                                  f'{{ background: {shade} !important; color: {_text_on(shade)} !important; }}')
                    if col.button(f"{int(v)}", key=f"ovnum_{ti}_{i}_{j}", type="tertiary", width="stretch",
                                  help=f"Open the {method} run in Gene scores"):
                        st.session_state["gs_run"] = sub.loc[(sub["mapping_id"] == m)
                                                             & (sub["method_label"] == method), "run_id"].iloc[0]
                        st.switch_page("views/gene_scores.py")
        # Fit this tab's grid exactly, so the row hover does not stick out past the last column.
        tab_w = DOTS_W + NAME_W + METHOD_W * len(mat.columns) + 2 * ACT_W + 0.1 * (len(mat.columns) + 3)
        first_act = 3 + len(mat.columns)
        grid_col = f'.st-key-ovgrid_{ti} [data-testid="stHorizontalBlock"] > [data-testid="stColumn"]'
        shades.append(f".st-key-ovgrid_{ti} {{ max-width: {tab_w}rem !important; }}")
        row_min = tab_w - NAME_W + NAME_MIN
        shades.append(f'.st-key-ovgrid_{ti} > div, [class*="st-key-ovrow-{ti}-"] {{ min-width: {row_min}rem; }}')
        shades.append(f"{grid_col}:nth-child(n+{first_act}) {{ flex: 0 0 {ACT_W}rem !important; "
                      f"width: {ACT_W}rem !important; }}")
        shades.append(f'[class*="st-key-ovrow-{ti}-"]:not(:hover):not(:focus-within) [data-testid="stHorizontalBlock"]'
                      f' > [data-testid="stColumn"]:nth-child(n+{first_act}) '
                      f"{{ opacity: 0; pointer-events: none; }}")
        st.html("<style>" + "\n".join(shades) + "</style>")
