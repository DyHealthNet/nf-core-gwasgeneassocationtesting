#!/usr/bin/env python3
"""Headless smoke test: render every page and the main interactions.

Usage: GWAS_REPORT_DATA=<outdir>/report_data python <app folder>/tests/smoke_test.py
"""

import sys
from pathlib import Path

from streamlit.testing.v1 import AppTest

APP = str(Path(__file__).resolve().parents[1] / "app.py")
PAGES = ["views/overview.py", "views/compare.py", "views/gene_scores.py",
         "views/mappings.py", "views/gene_lookup.py", "views/about.py"]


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

    for mode in ("fdr", "nominal", "topn"):
        at = fresh("views/compare.py")
        at.sidebar.radio[0].set_value(mode).run()
        ok &= check(at, f"compare with significance mode {mode}")

    at = fresh("views/compare.py")
    by_label(at.sidebar.toggle, "Only genes scored in all compared runs").set_value(True).run()
    ok &= check(at, "compare with common-genes-only")

    coding = "Protein-coding genes only"
    if not by_label(fresh().sidebar.toggle, coding).disabled:
        for page in PAGES:
            at = fresh(page)
            by_label(at.sidebar.toggle, coding).set_value(True).run()
            ok &= check(at, f"page {page} with protein-coding genes only")
    else:
        print("[skip] protein-coding genes only (bundle has no gene types)")

    for across in ("method_label", "gwas", "mapping_type", "tissue"):
        at = fresh("views/compare.py")
        by_label(at.selectbox, "Compare across").set_value(across).run()
        ok &= check(at, f"compare across {across}")

    at = fresh("views/gene_lookup.py")
    at.text_input[0].input("DRD2").run()
    ok &= check(at, "gene lookup DRD2")

    at = fresh("views/gene_scores.py")
    at.text_input[0].input("DRD2, MHC").run()
    ok &= check(at, "gene scores with highlight")

    if fresh().session_state["bundle"].has_snp_lists:
        at = fresh("views/gene_scores.py")
        ok &= check(at, "gene scores with locus plots of the top genes")
        ok &= check(at.slider[-1].set_value(2).run(), "gene scores with two locus plots")
        at = fresh("views/gene_lookup.py")
        at.text_input[0].input("HLA-C").run()
        ok &= check(at, "gene lookup with locus plot")
    else:
        print("[skip] locus plots (bundle has no SNP lists)")

    print("ALL OK" if ok else "FAILURES")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
