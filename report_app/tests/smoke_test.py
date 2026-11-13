#!/usr/bin/env python3
"""Headless smoke test: render every page and the main interactions.

Usage: GWAS_REPORT_DATA=<outdir>/report_data python <app folder>/tests/smoke_test.py
"""

import sys
from pathlib import Path

from streamlit.testing.v1 import AppTest

APP = str(Path(__file__).resolve().parents[1] / "app.py")
PAGES = ["views/overview.py", "views/compare.py", "views/gene_scores.py",
         "views/mappings.py", "views/reference.py", "views/gene_lookup.py", "views/about.py"]


def check(at, what):
    errors = [e.value for e in at.exception]
    status = "FAIL" if errors else "ok"
    print(f"[{status}] {what}")
    for err in errors:
        print("    ", str(err)[:2000])
    return not errors


def fresh(page=None):
    at = AppTest.from_file(APP, default_timeout=120)
    at.run()
    if page:
        at.switch_page(page)
        at.run()
    return at


def by_label(widgets, label):
    return next(w for w in widgets if w.label == label)


def main():
    ok = True
    for page in PAGES:
        ok &= check(fresh(page), f"page {page}")

    def confirmed(at, narrow=None):
        """What the user does on Compare: tick values in the filters (everything, or one value of `narrow`
        = (dim, value)), then press 'Confirm selection' to draw the plots."""
        runs = at.session_state["bundle"].runs
        for dim in at.session_state["bundle"].varying_dims:
            values = sorted(v for v in runs[dim].unique() if v != "n/a")
            at.session_state[f"cmp_{dim}"] = [narrow[1]] if narrow and narrow[0] == dim else values
        at.run()
        by_label(at.button, "Confirm selection").click().run()
        return at

    at = fresh("views/compare.py")
    assert len(at.info) and not at.tabs, "compare should wait for the confirm button"
    for mode in ("fdr", "nominal", "topn"):
        at = fresh("views/compare.py")
        at.sidebar.radio[0].set_value(mode).run()
        confirmed(at)
        ok &= check(at, f"compare with significance mode {mode}")

    at = fresh("views/compare.py")
    by_label(at.sidebar.toggle, "Only genes scored in all compared runs").set_value(True).run()
    confirmed(at)
    ok &= check(at, "compare with common-genes-only")

    coding = "Protein-coding genes only"
    if not by_label(fresh().sidebar.toggle, coding).disabled:
        for page in PAGES:
            at = fresh(page)
            by_label(at.sidebar.toggle, coding).set_value(True).run()
            ok &= check(at, f"page {page} with protein-coding genes only")
    else:
        print("[skip] protein-coding genes only (bundle has no gene types)")

    # Compare filters: narrow one dimension to its first value, the rest stay on all.
    runs = fresh().session_state["bundle"].runs
    for dim in ("method_label", "gwas", "mapping_type", "eqtl_tissue"):
        at = confirmed(fresh("views/compare.py"), (dim, sorted(v for v in runs[dim].unique() if v != "n/a")[0]))
        ok &= check(at, f"compare with {dim} narrowed to one value")

    at = fresh("views/reference.py")
    at.text_area(key="ref_paste").input("DRD2, GRIN2A, CACNA1C, TCF4, ZNF804A, NOT_A_GENE").run()
    ok &= check(at, "reference genes with a pasted list")
    ok &= check(at.radio(key="ref_side").set_value("lost").run(), "reference genes, lost genes")

    at = fresh("views/gene_lookup.py")
    at.text_input[0].input("DRD2").run()
    ok &= check(at, "gene lookup DRD2")

    at = fresh("views/gene_scores.py")
    at.text_input[0].input("DRD2, MHC").run()
    ok &= check(at, "gene scores with highlight")

    if fresh().session_state["bundle"].has_snp_lists:
        at = fresh("views/gene_lookup.py")
        at.text_input[0].input("HLA-C").run()
        ok &= check(at, "gene lookup with locus plot")
        # simulate a click on a Z bar
        at.session_state["lookup_track_goto"] = at.session_state["bundle"].runs["mapping_id"].astype(str).iloc[-1]
        ok &= check(at.run(), "gene lookup, track plot of a clicked mapping")
    else:
        print("[skip] locus plots (bundle has no SNP lists)")

    # Global order: every grouping x sort on every page; then each plot's own "Order" set to its last option.
    def ordered(at, group, sort):
        at.session_state["order_group"], at.session_state["order_sort"] = group, sort
        return at.run()

    def prepared(page):
        at = fresh(page)
        if page == "views/compare.py":
            confirmed(at)
        if page == "views/gene_lookup.py":
            at.text_input[0].input("DRD2").run()
        if page == "views/reference.py":
            at.text_area(key="ref_paste").input("DRD2, GRIN2A, CACNA1C, TCF4, ZNF804A, PPARG, TCF7L2").run()
        return at

    from gwasreport.order import GROUPS, SORTS, has_sheet
    sorts = [s for s in SORTS if s != "sheet" or has_sheet(fresh().session_state["bundle"])]
    for group in GROUPS:
        for sort in sorts:
            for page in ("views/overview.py", "views/mappings.py", "views/compare.py", "views/reference.py",
                         "views/gene_lookup.py", "views/gene_scores.py"):
                ok &= check(ordered(prepared(page), group, sort), f"{page} ordered by {group} / {sort}")
    for page in ("views/overview.py", "views/mappings.py", "views/compare.py", "views/reference.py",
                 "views/gene_lookup.py"):
        at = prepared(page)
        boxes = [w for w in at.selectbox if w.label == "Order"]
        for i in range(len(boxes)):
            for opt in [w for w in at.selectbox if w.label == "Order"][i].options[1:]:
                box = [w for w in at.selectbox if w.label == "Order"][i]
                raw = "cluster:" + opt.split(" · ", 1)[1] if opt.startswith("Clustering · ") else opt
                at.session_state[box.key] = raw  # the raw option (the shown one is format_func's text)
                ok &= check(at.run(), f"{page}: plot order '{opt}'")
        if not boxes:
            print(f"[info] {page}: no plot order shown")

    # Tissue groups set by hand: move the first setting into a new group, then into another setting's group.
    from gwasreport.order import OVERRIDES
    for target in ("Test group", None):
        at = fresh("views/mappings.py")
        at.session_state["order_group"] = "tissue"
        at.run()
        nodes = at.session_state["bundle"].__dict__.get("_order_cache", {})
        groups = next((c["groups"][1] for c in nodes.values() if "groups" in c), None)
        if groups is None or groups.empty:
            print("[skip] tissue groups by hand (no extension settings)")
            break
        first = groups.iloc[0]
        name = target or groups.iloc[-1]["name"]
        at.session_state[OVERRIDES] = {(first["col"], first["value"]): name}
        ok &= check(at.run(), f"tissue group by hand: {first['setting']} -> {name}")
        for page in ("views/overview.py", "views/compare.py"):
            at.switch_page(page)
            if page == "views/compare.py":
                confirmed(at)
            ok &= check(at.run(), f"{page} with a hand-set tissue group")

    print("ALL OK" if ok else "FAILURES")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
