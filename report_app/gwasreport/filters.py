"""Shared widgets: significance settings, cascading run filters, URL state."""

import pandas as pd
import streamlit as st

from .data import NA
from .stats import MODES, Significance

ALPHAS = [1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2]
ANY = "(any)"


def seed(key, default, parse=str):
    """Initialise session state from the URL (?key=value) once, else from default."""
    if key in st.session_state:
        return
    raw = st.query_params.get(key)
    if raw is not None:
        try:
            st.session_state[key] = parse(raw)
            return
        except (TypeError, ValueError):
            pass
    st.session_state[key] = default


def publish(*keys):
    """Mirror widget state into the URL so the current view can be bookmarked."""
    for key in keys:
        val = st.session_state.get(key)
        if val is None:
            continue
        st.query_params[key] = ",".join(map(str, val)) if isinstance(val, (list, tuple)) else str(val)


def restore(*keys):
    """Widget values kept by `keep` on an earlier visit of the page, for widgets whose key Streamlit dropped
    when another page was shown. Call before the widgets; a value another page set on purpose stays."""
    for key in keys:
        if key not in st.session_state and f"_kept_{key}" in st.session_state:
            st.session_state[key] = st.session_state[f"_kept_{key}"]


def keep(*keys):
    """Copy widget values to plain session keys, which survive a page switch (widget keys do not)."""
    for key in keys:
        if key in st.session_state:
            st.session_state[f"_kept_{key}"] = st.session_state[key]


def _bool(v):
    return str(v).lower() in ("1", "true", "yes")


def gene_universe_sidebar(bundle) -> bool:
    """'Protein-coding genes only' switch; returns whether it is on."""
    seed("coding_only", False, _bool)
    st.sidebar.header("Genes")
    st.sidebar.toggle(
        "Protein-coding genes only", key="coding_only", disabled=not bundle.has_gene_types,
        help="Restrict every page to protein-coding genes, as the nMAGMA paper does. Gene "
             "p-values do not change (each gene is tested on its own); the Bonferroni "
             "threshold and all per-run statistics are recomputed over the coding genes. "
             "Mapping statistics tables still count all genes."
             if bundle.has_gene_types else
             "This report data has no gene types; rebuild it with the current pipeline.")
    seed("common_only", False, _bool)
    st.sidebar.toggle("Only genes scored in all compared runs", key="common_only",
                      help="Mappings cover different genes. Turn this on to compare runs on "
                           "their shared genes only; significance is still called on each "
                           "run's full result.")
    publish("coding_only", "common_only")
    return bool(st.session_state["coding_only"]) and bundle.has_gene_types


def significance_sidebar() -> tuple:
    """Global significance controls; returns (Significance, common_genes_only)."""
    seed("sig_mode", "bonferroni", lambda v: v if v in MODES else "bonferroni")
    seed("sig_alpha", 0.05, lambda v: min(ALPHAS, key=lambda a: abs(a - float(v))))
    seed("sig_top_n", 100, int)

    st.sidebar.header("Significance")
    mode = st.sidebar.radio("Call genes significant by", list(MODES), format_func=MODES.get,
                            key="sig_mode")
    if mode == "topn":
        st.sidebar.slider("N genes", 10, 1000, step=10, key="sig_top_n")
    else:
        st.sidebar.select_slider("α", options=ALPHAS, key="sig_alpha",
                                 format_func=lambda a: f"{a:g}")
    publish("sig_mode", "sig_alpha", "sig_top_n")
    sig = Significance(st.session_state["sig_mode"], st.session_state["sig_alpha"],
                       st.session_state["sig_top_n"])
    return sig, st.session_state["common_only"]


def cascade(runs: pd.DataFrame, dims: dict, key_prefix, skip=(), defaults=None, container=None):
    """One select box per dimension, each limited to values left by the ones before it.

    Returns the filtered runs and the chosen values ({dim: value or ANY}).
    """
    container = container or st
    defaults = defaults or {}
    chosen = {}
    cols = container.columns(min(len(dims), 4) or 1)
    i = 0
    for dim, label in dims.items():
        if dim in skip:
            continue
        options = [ANY] + sorted(runs[dim].unique(), key=lambda v: (v == NA, v))
        key = f"{key_prefix}_{dim}"
        seed(key, defaults.get(dim, ANY))
        if st.session_state[key] not in options:
            st.session_state[key] = ANY
        with cols[i % len(cols)]:
            value = st.selectbox(label, options, key=key)
        i += 1
        chosen[dim] = value
        if value != ANY:
            runs = runs[runs[dim] == value]
    publish(*[f"{key_prefix}_{d}" for d in chosen])
    return runs, chosen


def run_picker(bundle, key, label="Runs", max_selections=None, default=None, help=None):
    runs = bundle.runs
    labels = dict(zip(runs["run_id"], runs["run_label"]))
    seed(key, default or [], lambda v: [r for r in v.split(",") if r in labels])
    st.session_state[key] = [r for r in st.session_state[key] if r in labels]
    picked = multicheck(label, list(labels), key=key, format_func=labels.get,
                        max_selections=max_selections, help=help, bulk=False)
    publish(key)
    return picked


def _toggle(key, option, limit):
    cur = list(st.session_state[key])
    if option in cur:
        cur.remove(option)
    elif limit is None or len(cur) < limit:
        cur.append(option)
    st.session_state[key] = cur


def _set(key, options, limit, add=False):
    cur = list(st.session_state[key]) if add else []
    cur += [o for o in options if o not in cur]
    st.session_state[key] = cur[:limit] if limit else cur


def multicheck(label, options, key, default=None, format_func=str, max_selections=None, help=None,
               groups=None, bulk=True):
    """Pick several options from one list, every option always visible with a tick.

    Streamlit's own multi-select drops chosen options from its list; this one keeps the full list in
    a popover, ticks what is selected and unticks to remove. `groups` ({name: options}) add
    "all <name>" buttons that add those options. The selection lives in st.session_state[key] (a list in
    option order), like the multiselect it replaces.
    """
    options = list(options)
    if key not in st.session_state:
        st.session_state[key] = list(default) if default is not None else []
    cur = [o for o in options if o in st.session_state[key]]
    if max_selections:
        cur = cur[:max_selections]
    st.session_state[key] = cur
    n = len(cur)
    summary = "all" if n == len(options) and n else "none" if n == 0 else f"{n} of {len(options)}"
    with st.popover(f"{label}: {summary}", width="stretch", help=help):
        with st.container(horizontal=True):
            if bulk:
                st.button("All", key=f"{key}__all", type="tertiary", on_click=_set,
                          args=(key, options, max_selections))
                st.button("None", key=f"{key}__none", type="tertiary", on_click=_set, args=(key, [], None))
            for gname, gopts in (groups or {}).items():
                st.button(f"All {gname}", key=f"{key}__g_{gname}", type="tertiary", on_click=_set,
                          args=(key, [o for o in options if o in set(gopts)], max_selections, True),
                          disabled=not any(o in set(gopts) for o in options))
        if max_selections:
            st.caption(f"Up to {max_selections}.")
        with st.container(height=min(420, 36 * len(options) + 20)):
            full = max_selections is not None and n >= max_selections
            for i, o in enumerate(options):
                ck = f"{key}__ck{i}"
                st.session_state[ck] = o in cur
                st.checkbox(str(format_func(o)), key=ck, on_change=_toggle, args=(key, o, max_selections),
                            disabled=full and o not in cur)
    return [o for o in options if o in st.session_state[key]]


def cascade_multi(runs: pd.DataFrame, dims: dict, key_prefix):
    """One checklist per dimension, each limited to the values left by the ones before it.

    Everything starts selected ("all"); a dimension that is still "all" stays "all" when an earlier
    filter narrows its options. Returns the filtered runs and the names of dimensions with nothing
    selected (the caller should ask for at least one).
    """
    cols = st.columns(min(len(dims), 4) or 1)
    empty = []
    for i, (dim, label) in enumerate(dims.items()):
        options = sorted(runs[dim].unique(), key=lambda v: (v == NA, v))
        # "n/a" means the setting does not apply to that run (e.g. no tissue for a positional-only mapping).
        # Mapping type already decides which of those runs are in, so it is no choice here: those runs pass
        # every filter of such a setting, and the setting is hidden when no run has a value for it.
        applies = dim not in ("gwas", "method_label", "mapping_type")
        if applies:
            options = [o for o in options if o != NA]
            if not options:
                continue
        key = f"{key_prefix}_{dim}"
        prev = st.session_state.get(f"{key}__opts")
        if key not in st.session_state or (prev is not None and set(st.session_state[key]) == set(prev)):
            st.session_state[key] = list(options)
        st.session_state[f"{key}__opts"] = list(options)
        with cols[i % len(cols)]:
            chosen = multicheck(label, options, key=key)
        if not chosen:
            empty.append(label)  # not filtered on meanwhile, so the later lists keep their values
            continue
        runs = runs[runs[dim].isin([*chosen, NA] if applies else chosen)]
    return runs, empty
