"""One order for mappings, GWAS and methods on every page, the tissue groups it can use, and the per-plot
override ("Global" or the plot's own metric / clustering).

The global order is chosen in the sidebar in two steps: a grouping (none / tissue / positional window) and a
sort inside it (samplesheet / extensions / mapping size). Everything is computed once per bundle from the run
columns, not from the mapping names
"""

import re
from collections import Counter

import numpy as np
import pandas as pd
import streamlit as st

GROUPS = {"none": "No grouping", "tissue": "Tissue", "window": "Positional window", "method": "Method"}
SORTS = {"extension": "Extensions", "sheet": "Samplesheet", "size": "Mapping size"}  # the first is the default
# Extension columns, in the order a mapping's tissue is taken from (TOM always comes with eQTL)
SOURCES = {"eqtl_tissue": "eQTL", "hic_file": "Hi-C", "tom_expr": "TOM"}
TAG_OF = {"eqtl_tissue": "EQTL", "hic_file": "HIC", "tom_expr": "TOM"}  # their tag in mapping names
METHOD_ORDER = ["MAGMA", "PascalX", "mBAT-combo", "mBAT", "fastBAT", "VEGAS2"]
GLOBAL = "global"
CLUSTER = "cluster"
INF = float("inf")
# Words that say what kind of data a setting is, not which tissue: never used to match tissues
_STOP = {"hic", "eqtl", "eqtls", "tom", "nmagma", "signifgenepairs", "expression", "gtex", "v8", "gene", "genes",
         "independent", "log2cpm", "the", "and"}


# --------------------------------------------------------------------------- #
# Per-bundle tables
# --------------------------------------------------------------------------- #

OVERRIDES = "tissue_overrides"  # session key: {(column, value): group name} set by hand in the sidebar


def _overrides():
    return dict(st.session_state.get(OVERRIDES) or {})


def _cache(bundle):
    """Cached tables of this bundle under the current hand-set tissue groups (they change groups, order, colours)"""
    sig = frozenset(_overrides().items())
    return bundle.__dict__.setdefault("_order_cache", {}).setdefault(sig, {})


def _value(col, v):
    """The setting as one comparable string, None when the mapping has none"""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    s = str(v).strip()
    if s.lower() in ("", "none", "n/a", "nan"):
        return None
    if col == "tom_expr":  # runs carry the tidied name, mapping_stats the raw one
        s = re.sub(r"^nMAGMA_|_signifgenepairs$", "", s)
    return s


def has_sheet(bundle):
    """True when the bundle knows the samplesheet row of its runs (built with report_order.csv)"""
    return "sheet_row" in bundle.runs and bundle.runs["sheet_row"].notna().any()


def mappings(bundle):
    """One row per mapping_id: label, window, extension settings, samplesheet row, size, the GWAS using it"""
    c = _cache(bundle)
    if "maps" in c:
        return c["maps"]
    runs = bundle.runs.assign(mapping_id=bundle.runs["mapping_id"].astype(str))
    ms = bundle.mapping_stats.assign(mapping_id=bundle.mapping_stats["mapping_id"].astype(str))
    only_runs = runs[~runs["mapping_id"].isin(ms["mapping_id"])].drop_duplicates("mapping_id")
    base = (pd.concat([ms, only_runs], ignore_index=True) if len(only_runs) else ms)
    base = base.drop_duplicates("mapping_id").set_index("mapping_id")
    out = pd.DataFrame(index=base.index)
    out["label"] = base["mapping_label"].astype(str)
    for col in ("pos_up", "pos_down"):
        out[col] = pd.to_numeric(base[col], errors="coerce") if col in base else np.nan
    for col in SOURCES:
        out[col] = [_value(col, v) for v in base[col]] if col in base else None
    sheet = runs.groupby("mapping_id")["sheet_row"].min() if "sheet_row" in runs else pd.Series(dtype=float)
    out["sheet"] = sheet.reindex(out.index).astype(float).fillna(INF)
    out["n_pairs"] = (pd.to_numeric(base["n_pairs"], errors="coerce").fillna(INF)
                      if "n_pairs" in base else INF)
    gwas = runs.groupby("mapping_id")["gwas"].agg(lambda g: frozenset(g))
    out["gwas"] = [gwas.get(m, frozenset()) for m in out.index]
    c["maps"] = out
    return out


def _words(text):
    """Lower-case words of a setting; CamelCase and digits are split ('PacreaticIslets' -> pacreatic, islets)"""
    text = re.sub(r"([a-z])([A-Z])", r"\1 \2", str(text))
    return {w for w in re.split(r"[^a-z0-9]+", text.lower()) if len(w) >= 3 and w not in _STOP and not w.isdigit()}


def _pretty(text):
    return str(text).replace("_", " ")


def tissue_groups(bundle):
    """Which eQTL / Hi-C / TOM settings belong to one tissue, worked out without a tissue map.

    Criteria, in this order, each only for settings the earlier ones left without a partner of the other source:
      1. used together in one mapping (eQTL Brain Cortex + Hi-C DLPFC): each is the other's most frequent partner;
      2. a shared word that occurs in no other setting of either source ('Liver' in eQTL Liver and Hi-C Liver_hic);
      3. the same position in the samplesheet (the k-th eQTL tissue with the k-th Hi-C tissue), only when both
         sources have the same number of settings left;
      4. otherwise a group of its own.
    Then the groups set by hand in the sidebar (session key OVERRIDES: setting -> group name) win; settings
    with the same group name (case ignored) form one group.
    Groups are ranked by how many GWAS use them (more first), then by samplesheet position, then by name.

    Returns (group of each node {(column, value): group id}, table with one row per setting: group (rank), name,
    n_gwas, source, setting, setting_gwas, how, col, value, auto (the automatic group name), manual)"""
    c = _cache(bundle)
    if "groups" in c:
        return c["groups"]
    maps = mappings(bundle)
    nodes = {}  # node -> [first sheet row, GWAS set]
    pair_counts = Counter()
    for _, m in maps.iterrows():
        here = [(col, m[col]) for col in SOURCES if m[col] is not None]
        for n in here:
            first, gw = nodes.get(n, (INF, frozenset()))
            nodes[n] = (min(first, m["sheet"]), gw | m["gwas"])
        for i, a in enumerate(here):
            for b in here[i + 1:]:
                pair_counts[(a, b)] += 1
                pair_counts[(b, a)] += 1
    parent = {n: n for n in nodes}
    how = {}

    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n

    def link(a, b, why):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
            how.setdefault(a, why)
            how.setdefault(b, why)

    by_source = {col: sorted((n for n in nodes if n[0] == col), key=lambda n: (nodes[n][0], n[1].lower()))
                 for col in SOURCES}

    # 1. used together in a mapping
    def best(a, col):
        counts = {b: k for (x, b), k in pair_counts.items() if x == a and b[0] == col}
        if not counts:
            return None
        top = max(counts.values())
        winners = [b for b, k in counts.items() if k == top]
        return winners[0] if len(winners) == 1 else None

    for col_a in SOURCES:
        for a in by_source[col_a]:
            for col_b in SOURCES:
                if col_b != col_a:
                    b = best(a, col_b)
                    if b is not None and best(b, col_a) == a:
                        link(a, b, "used together in a mapping")

    def unmatched(col, other):
        """Settings of `col` whose group has no setting of `other` yet"""
        with_other = {find(n) for n in by_source[other]}
        return [n for n in by_source[col] if find(n) not in with_other]

    pairs = [("eqtl_tissue", "hic_file"), ("eqtl_tissue", "tom_expr"), ("hic_file", "tom_expr")]
    # 2. a word found in exactly one setting of each source
    for s, t in pairs:
        ws = {n: _words(n[1]) for n in by_source[s]}
        wt = {n: _words(n[1]) for n in by_source[t]}
        count_s = Counter(w for v in ws.values() for w in v)
        count_t = Counter(w for v in wt.values() for w in v)
        left_s, left_t = unmatched(s, t), unmatched(t, s)

        def cands(a, mine, theirs, left):
            return {(b, w) for b in left for w in mine[a] & theirs[b] if count_s[w] == 1 and count_t[w] == 1}

        for a in left_s:
            ca = cands(a, ws, wt, left_t)
            if len({b for b, _ in ca}) != 1:
                continue
            b, w = next(iter(ca))
            if {x for x, _ in cands(b, wt, ws, left_s)} == {a}:
                link(a, b, f"shared word '{w}'")
    # 3. same position in the samplesheet
    if has_sheet(bundle):
        for s, t in pairs:
            left_s, left_t = unmatched(s, t), unmatched(t, s)
            if left_s and len(left_s) == len(left_t):
                for a, b in zip(left_s, left_t):
                    link(a, b, "same position in the samplesheet")

    def ordered(members):
        return sorted(members, key=lambda n: (list(SOURCES).index(n[0]), nodes[n][0], n[1].lower()))

    comps = {}
    for n in nodes:
        comps.setdefault(find(n), []).append(n)
    auto = {n: _pretty(ordered(members)[0][1]) for members in comps.values() for n in members}
    hand = {n: str(v).strip() for n, v in _overrides().items() if n in nodes and str(v).strip()}
    named = {}  # the final groups: by group name, case ignored; a name keeps its first spelling
    for n in nodes:
        name = hand.get(n, auto[n])
        named.setdefault(name.lower(), (name, []))[1].append(n)
    rows = []
    for name, members in named.values():
        members = ordered(members)
        gwas = frozenset().union(*(nodes[n][1] for n in members))
        first = min(nodes[n][0] for n in members)
        rows.append({"members": members, "name": name, "n_gwas": len(gwas), "first": first})
    rows.sort(key=lambda r: (-r["n_gwas"], r["first"], r["name"].lower()))
    node_group, table = {}, []
    for rank, r in enumerate(rows):
        for n in r["members"]:
            node_group[n] = rank
            table.append({"group": rank, "name": r["name"], "n_gwas": r["n_gwas"], "source": SOURCES[n[0]],
                          "setting": _pretty(n[1]), "setting_gwas": len(nodes[n][1]),
                          "how": "set by hand" if n in hand else how.get(n, "on its own"),
                          "col": n[0], "value": n[1], "auto": auto[n], "manual": n in hand})
    c["groups"] = (node_group, pd.DataFrame(table))
    return c["groups"]


def _mapping_table(bundle):
    """mappings() plus the sort parts every order uses: extension key and tissue group rank"""
    c = _cache(bundle)
    if "table" in c:
        return c["table"]
    maps = mappings(bundle).copy()
    node_group, _ = tissue_groups(bundle)
    has_pos = maps["pos_up"].notna()
    ext = []
    for m, pos in zip(maps.itertuples(), has_pos):
        has = (bool(pos), m.eqtl_tissue is not None, m.hic_file is not None, m.tom_expr is not None)
        ext.append((sum(has), tuple(not h for h in has),
                    m.pos_up if pos else -1, m.pos_down if pos else -1))
    maps["ext"] = ext
    maps["has_pos"] = has_pos
    maps["group"] = [next((node_group[(col, getattr(m, col))] for col in SOURCES if getattr(m, col) is not None), -1)
                     for m in maps.itertuples()]
    c["table"] = maps
    return maps


# --------------------------------------------------------------------------- #
# The global choice
# --------------------------------------------------------------------------- #

def choice(bundle):
    """(group, sort) as chosen in the sidebar; samplesheet falls back to extensions in an older bundle"""
    group = st.session_state.get("order_group", "none")
    sort = st.session_state.get("order_sort") or "extension"
    if sort == "sheet" and not has_sheet(bundle):
        sort = "extension"
    return (group if group in GROUPS else "none"), (sort if sort in SORTS else "extension")


def describe(bundle):
    group, sort = choice(bundle)
    return SORTS[sort] + ("" if group == "none" else f", grouped by {GROUPS[group].lower()}")


def sidebar(bundle):
    """The sidebar's order section (under "Visualisation")"""
    sorts = [s for s in SORTS if s != "sheet" or has_sheet(bundle)]
    if st.session_state.get("order_sort") not in sorts:
        st.session_state["order_sort"] = sorts[0]
    st.sidebar.selectbox("Order mappings by", sorts, key="order_sort", format_func=SORTS.get,
                         help="Used by every plot and list, unless a plot's own 'Order' says otherwise. "
                              "Samplesheet: the row order of the samplesheet (a mapping used by several rows "
                              "stands at its first). Extensions: positional only, then + eQTL, + Hi-C, "
                              "+ eQTL + Hi-C, + eQTL + TOM, + eQTL + Hi-C + TOM; within each by window size. "
                              "Mapping size: fewest gene–SNP pairs first."
                              + ("" if has_sheet(bundle) else " This bundle has no samplesheet order "
                                                              "(built before it was added)."))
    st.sidebar.selectbox("Group mappings by", list(GROUPS), key="order_group", format_func=GROUPS.get,
                         help="Tissue: positional-only mappings first, then one block per tissue (the tissues "
                              "used by most GWAS first). Positional window: one block per window, smallest first. "
                              "Method: one block per method in lists of runs (MAGMA, then PascalX, ...); "
                              "lists of mappings keep the plain order.")
    tissue_editor(bundle)


def _apply_edits(key, table):
    """on_change of the tissue editor: its edited group names become hand-set groups"""
    hand = _overrides()
    for row, change in st.session_state[key].get("edited_rows", {}).items():
        if "group" not in change:
            continue
        r = table.iloc[int(row)]
        name = str(change["group"] or "").strip()
        node = (r["col"], r["value"])
        if not name or name.lower() == str(r["auto"]).lower():
            hand.pop(node, None)  # empty or the automatic name: back to automatic
        else:
            hand[node] = name
    st.session_state[OVERRIDES] = hand
    st.session_state["tissue_editor_ver"] = st.session_state.get("tissue_editor_ver", 0) + 1  # fresh editor


def _reset_groups():
    st.session_state[OVERRIDES] = {}
    st.session_state["tissue_editor_ver"] = st.session_state.get("tissue_editor_ver", 0) + 1


def tissue_editor(bundle):
    """Sidebar expander: every eQTL / Hi-C / TOM setting with its tissue group, the group editable by hand.
    Groups drive the tissue grouping, the tie order of the extension sort and the tag colours"""
    _, table = tissue_groups(bundle)
    if table.empty:
        return
    table = table.reset_index(drop=True)
    key = f"tissue_editor_{st.session_state.get('tissue_editor_ver', 0)}"
    with st.sidebar.expander("Tissue groups"):
        st.caption("Found automatically (used together in a mapping, else a shared word, else the same "
                   "samplesheet position). Type another group name to move a setting, a new name for a group of "
                   "its own; clear it to go back. Used for grouping by tissue and for the tag colours.")
        shown = pd.DataFrame({"setting": [("✎ " if m else "") + f"{src} · {v}" for m, src, v in
                                          zip(table["manual"], table["source"], table["setting"])],
                              "group": table["name"]})
        st.data_editor(shown, key=key, hide_index=True, width="stretch", disabled=["setting"],
                       on_change=_apply_edits, args=(key, table),
                       column_config={"setting": st.column_config.TextColumn("Setting", help="✎ = set by hand"),
                                      "group": st.column_config.TextColumn("Group", help="Settings with the same "
                                                                           "group name form one tissue group.")})
        if table["manual"].any():
            st.button("Reset to automatic", key="tissue_reset", type="tertiary", on_click=_reset_groups)


def _key(m, group, sort):
    if group == "tissue":
        pre = (m.group,)
    elif group == "window":
        pre = (0 if m.has_pos else 1, m.pos_up if m.has_pos else 0, m.pos_down if m.has_pos else 0)
    else:
        pre = ()
    if sort == "sheet":
        body = (m.sheet, m.ext, m.group, m.label)
    elif sort == "size":
        body = (m.n_pairs, m.ext, m.group, m.label)
    else:
        body = (m.ext, m.group, m.sheet, m.label)
    return pre + body


def rank(bundle, group=None, sort=None):
    """{mapping_id: position} in the global order (or the given one)"""
    g, s = choice(bundle)
    group, sort = group or g, sort or s
    c = _cache(bundle)
    if ("rank", group, sort) not in c:
        maps = _mapping_table(bundle)
        ids = sorted(maps.index, key=lambda i: _key(maps.loc[i], group, sort))
        c[("rank", group, sort)] = {i: k for k, i in enumerate(ids)}
    return c[("rank", group, sort)]


def label_rank(bundle):
    """{mapping label: position}: for places keyed by the label (several ids can share one label)"""
    maps = mappings(bundle)
    out = {}
    for mid, k in rank(bundle).items():
        lbl = maps.at[mid, "label"]
        out[lbl] = min(k, out.get(lbl, k))
    return out


def sort_ids(bundle, ids):
    r = rank(bundle)
    return sorted(ids, key=lambda i: r.get(str(i), len(r)))


def sort_labels(bundle, labels):
    r = label_rank(bundle)
    return sorted(labels, key=lambda lbl: (r.get(lbl, len(r)), lbl))


def method_key(method):
    """MAGMA, PascalX, mBAT-combo, mBAT, fastBAT, then other methods, then the baseline scoring methods"""
    m = str(method)
    if m in METHOD_ORDER:
        return (0, METHOD_ORDER.index(m), m)
    return (2 if m.lower().startswith("baseline") else 1, 0, m)


def methods(values):
    return sorted(dict.fromkeys(values), key=method_key)


def gwas(bundle, values):
    """GWAS in samplesheet order (their first row), else alphabetical"""
    values = list(dict.fromkeys(values))
    if not has_sheet(bundle):
        return sorted(values)
    first = bundle.runs.groupby("gwas")["sheet_row"].min()
    return sorted(values, key=lambda g: (first.get(g, INF), str(g)))


def sort_runs(bundle, runs, by=("gwas", "mapping", "method")):
    """`runs` (with gwas, mapping_id, method_label) sorted level by level in `by`; grouped by method, the method
    comes first"""
    if choice(bundle)[0] == "method" and "method" in by:
        by = ("method", *(k for k in by if k != "method"))
    r = rank(bundle)
    g = {v: k for k, v in enumerate(gwas(bundle, runs["gwas"]))}
    keys = {"gwas": runs["gwas"].map(g),
            "mapping": runs["mapping_id"].astype(str).map(lambda m: r.get(m, len(r))),
            "method": runs["method_label"].map(lambda m: method_key(m))}
    tmp = runs.assign(**{f"_o_{k}": keys[k] for k in by})
    return tmp.sort_values([f"_o_{k}" for k in by], kind="stable").drop(columns=[f"_o_{k}" for k in by])


def setting_rank(bundle):
    """{(tag, detail as in mapping names): sort key} of every eQTL / Hi-C / TOM setting: its tissue group's rank,
    then how many GWAS use the setting, then its samplesheet row. Colours are handed out in this order, so the
    tissues used most get the first colours and matched tissues (eQTL Cortex, Hi-C DLPFC) share one"""
    c = _cache(bundle)
    if "settings" in c:
        return c["settings"]
    from .labels import source_parts  # labels imports this module

    maps = mappings(bundle)
    node_group, _ = tissue_groups(bundle)
    gw = {}
    for m in maps.itertuples():
        for col in SOURCES:
            v = getattr(m, col)
            if v is not None:
                first, s = gw.get((col, v), (INF, frozenset()))
                gw[(col, v)] = (min(first, m.sheet), s | m.gwas)
    out = {}
    for m in maps.itertuples():
        parts = source_parts(m.label)
        for col, tag in TAG_OF.items():
            v = getattr(m, col)
            if v is None or tag not in parts:
                continue
            key = (node_group.get((col, v), INF), -len(gw[(col, v)][1]), gw[(col, v)][0], m.sheet)
            out[(tag, parts[tag])] = min(key, out.get((tag, parts[tag]), key))
    c["settings"] = out
    return out


def n_extensions(row):
    return sum(_value(col, row.get(col)) is not None for col in SOURCES)


def more_extended(bundle, row_a, row_b):
    """(fewer, more): the two runs ordered so that `more` has more extensions (eQTL / Hi-C / TOM), then the larger
    positional window, then the later place in the global order. ΔZ is Z(more) − Z(fewer)"""
    def key(row):
        window = sum(float(row.get(c)) for c in ("pos_up", "pos_down") if pd.notna(row.get(c)))
        return (n_extensions(row), window, rank(bundle).get(str(row["mapping_id"]), 0), method_key(row["method_label"]))
    return (row_a, row_b) if key(row_a) <= key(row_b) else (row_b, row_a)


# --------------------------------------------------------------------------- #
# Per-plot override
# --------------------------------------------------------------------------- #

def cluster_order(sim: pd.DataFrame):
    """Leaf order of an average-linkage clustering of a similarity matrix (1 = same; distance 1 − similarity).
    Merged clusters are joined at their closest ends, so neighbours in the order are similar"""
    ids = list(sim.index)
    n = len(ids)
    if n < 3:
        return ids
    d = 1 - sim.reindex(index=ids, columns=ids).to_numpy(dtype=float)
    d = np.where(np.isfinite(d), d, np.nanmax(np.where(np.isfinite(d), d, np.nan)) if np.isfinite(d).any() else 1)
    d = (d + d.T) / 2
    np.fill_diagonal(d, 0)
    cl = np.where(np.eye(n, dtype=bool), np.inf, d)
    sizes = np.ones(n)
    leaves = [[i] for i in range(n)]
    alive = np.ones(n, dtype=bool)
    for _ in range(n - 1):
        masked = np.where(alive[:, None] & alive[None, :], cl, np.inf)
        i, j = np.unravel_index(np.argmin(masked), masked.shape)
        i, j = min(i, j), max(i, j)
        a, b = leaves[i], leaves[j]
        options = [a + b, a + b[::-1], a[::-1] + b, a[::-1] + b[::-1]]
        joins = [d[a[-1], b[0]], d[a[-1], b[-1]], d[a[0], b[0]], d[a[0], b[-1]]]
        leaves[i] = options[int(np.argmin(joins))]
        row = (cl[i] * sizes[i] + cl[j] * sizes[j]) / (sizes[i] + sizes[j])
        cl[i, :], cl[:, i] = row, row
        cl[i, i] = np.inf
        sizes[i] += sizes[j]
        alive[j] = False
    return [ids[k] for k in leaves[int(np.flatnonzero(alive)[0])]]


def order_choice(container, key, metric_names=(), cluster_names=(), help=None):
    """The selectbox of a plot's own order; returns the picked option (for `apply_order`)"""
    bundle = st.session_state.get("bundle")
    options = [GLOBAL, *metric_names, *(f"{CLUSTER}:{c}" for c in cluster_names)]
    if st.session_state.get(key) not in options:
        st.session_state[key] = GLOBAL

    def fmt(o):
        if o == GLOBAL:  # a fixed text: a label that changes with the sidebar would reset the choice
            return "Global (sidebar order)"
        return f"Clustering · {o.split(':', 1)[1]}" if o.startswith(f"{CLUSTER}:") else o

    now = f" Now: {describe(bundle)}." if bundle is not None else ""
    return container.selectbox("Order", options, key=key, format_func=fmt, width=360,
                               help=(help or "Global: the order chosen in the sidebar. A metric: largest first. "
                                             "Clustering: similar ones next to each other.") + now)


def apply_order(picked, ids, metrics=None, clusters=None):
    """`ids` (in global order) in the order `picked`: GLOBAL, a name in `metrics` ({name: {id: value}}, largest
    first, ties and missing values in global order) or 'cluster:<name>' of `clusters` ({name: similarity
    DataFrame over ids})"""
    ids = list(ids)
    if picked == GLOBAL or picked is None:
        return ids
    if picked.startswith(f"{CLUSTER}:"):
        sim = (clusters or {}).get(picked.split(":", 1)[1])
        return ids if sim is None else cluster_order(sim.reindex(index=ids, columns=ids))
    vals = (metrics or {}).get(picked)
    if vals is None:
        return ids
    pos = {i: k for k, i in enumerate(ids)}
    return sorted(ids, key=lambda i: (pd.isna(vals.get(i)), -(vals.get(i) if pd.notna(vals.get(i)) else 0), pos[i]))


def plot_order(container, key, ids, metrics=None, clusters=None, help=None):
    """A plot's own "Order" choice: Global (the sidebar's), one of `metrics` or a clustering of one of
    `clusters` (see apply_order). `ids` come in global order; returns them in the chosen one"""
    picked = order_choice(container, key, list(metrics or {}), list(clusters or {}), help)
    return apply_order(picked, ids, metrics, clusters)
