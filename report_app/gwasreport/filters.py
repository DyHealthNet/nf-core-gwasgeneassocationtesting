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
    publish("coding_only")
    return bool(st.session_state["coding_only"]) and bundle.has_gene_types


def significance_sidebar() -> tuple:
    """Global significance controls; returns (Significance, common_genes_only)."""
    seed("sig_mode", "bonferroni", lambda v: v if v in MODES else "bonferroni")
    seed("sig_alpha", 0.05, lambda v: min(ALPHAS, key=lambda a: abs(a - float(v))))
    seed("sig_top_n", 100, int)
    seed("common_only", False, _bool)

    st.sidebar.header("Significance")
    mode = st.sidebar.radio("Call genes significant by", list(MODES), format_func=MODES.get,
                            key="sig_mode")
    if mode == "topn":
        st.sidebar.slider("N genes", 10, 1000, step=10, key="sig_top_n")
    else:
        st.sidebar.select_slider("α", options=ALPHAS, key="sig_alpha",
                                 format_func=lambda a: f"{a:g}")
    st.sidebar.toggle("Only genes scored in all compared runs", key="common_only",
                      help="Mappings cover different genes. Turn this on to compare runs on "
                           "their shared genes only; significance is still called on each "
                           "run's full result.")
    publish("sig_mode", "sig_alpha", "sig_top_n", "common_only")
    sig = Significance(st.session_state["sig_mode"], st.session_state["sig_alpha"],
                       st.session_state["sig_top_n"])
    st.sidebar.caption(f"Current rule: **{sig.describe()}**")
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
    picked = st.multiselect(label, list(labels), format_func=labels.get, key=key,
                            max_selections=max_selections, help=help)
    publish(key)
    return picked
