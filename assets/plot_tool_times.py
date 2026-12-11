#!/usr/bin/env python3
"""Plot the run times of the gene-scoring tools from a Nextflow execution trace.

Reads <outdir>/pipeline_info/execution_trace_*.txt and the MAGMA analyses manifest
(<outdir>/magma/magma_analyses_manifest.csv), which links each analysis hash (the
"_<12 hex>" in the task names) to its samplesheet row (gwas_phenocode).

The figure has two parts:
  top     one panel per tool (MAGMA, PascalX, VEGAS2, mBAT-combo, mean-chi2):
          run time against the GWAS size, one line per mapping (positional only vs
          all mappings). Log-log axes, so the slope shows how the tool scales.
  bottom  every other step (converters, SNP-to-gene mapping, reference panel), the
          longest instance per process.

A task that did not finish is drawn as a hollow marker: FAILED with exit 137 (out of
memory) at the time of its last attempt, labelled "OOM <time>"; ABORTED (killed when the
run stopped) at the time it ran until then, ">= <time>"; other failures (e.g.
the SLURM time limit) at the limit, "> <limit> h". CACHED tasks of a -resume run count with their original time. Tool runs not in the trace (still running or never started) are left
out, or, with --fill-missing (for a stopped run), drawn as unfinished too.
With --running (for a live run), tasks still running are drawn as hollow markers at
the time they have run so far, labelled ">= <time>". They are read from the
run's .nextflow.log (submitted tasks without an .exitcode in their work dir).

Usage:
  python plot_tool_times.py TRACE [--manifest CSV] [--out PNG] [--limit-hours 4]
                                  [--fill-missing] [--running [--nextflow-log LOG]]

Needs matplotlib (e.g. ~/.conda/envs/py_base/bin/python).
"""
import argparse
import csv
import re
import sys
import time
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

# Tools scored once per samplesheet row: trace process name -> panel title
TOOLS = {
    "MAGMA": "MAGMA",
    "PASCALX": "PascalX",
    "VEGAS2": "VEGAS2",
    "MBAT_COMBO": "mBAT-combo\n(+ mBAT, fastBAT)",
    "MEAN_SNP_PVALUE": "Mean-chi2 baseline",
}
# Mapping series: phenocode suffix -> (legend label, colour, marker)
SERIES = {
    "pos": ("Positional only", "#257de0", "o"),
    "all": ("All mappings", "#f47230", "s"),
}
# Tools that score only some rows: VEGAS2 builds its own windows, so only window-only rows
TOOL_SERIES = {"VEGAS2": ["pos"]}
INK = "#1f1f1f"        # primary text
INK_2 = "#6b6b6b"      # secondary text, axes
GRID = "#e6e6e6"
BAR = "#257de0"
# Display names of the words in process names (rest stays as is)
WORDS = {"MAGMA": "MAGMA", "PASCALX": "PascalX", "VEGAS2": "VEGAS2", "MBAT": "mBAT",
         "COMBO": "combo", "GWAS": "GWAS", "SNP2GENE": "SNP2GENE", "EQTL": "eQTL",
         "HIC": "Hi-C", "TOM": "TOM", "CONVERTER": "converter", "REFPANEL": "ref. panel",
         "MAPPING": "mapping", "OUTPUT": "output", "BASELINE": "baseline",
         "COMPILE": "compile", "POSITIONAL": "positional", "MERGE": "merge",
         "NETWORK": "network", "REPORT": "report", "GENE": "gene", "INFO": "info"}
# Finished task states; CACHED (a -resume run) carries the time of the original run
DONE = {"COMPLETED", "CACHED"}
HASH = re.compile(r"_([0-9a-f]{12})\)")
ROW = re.compile(r"^(.*?)_(pos|all)$")       # afib_genes100_pos -> (afib_genes100, pos)
SIZE = re.compile(r"(\d+)")                  # gene count in the GWAS name


def seconds(d):
    """Nextflow duration ('1h 2m 3s', '226ms') -> seconds"""
    units = {"ms": 1e-3, "s": 1, "m": 60, "h": 3600, "d": 86400}
    return sum(float(v) * units[u] for v, u in re.findall(r"([\d.]+)(ms|s|m|h|d)", d or ""))


def fmt(s):
    if s < 60:
        return f"{s:.0f}s"
    if s < 3600:
        if s >= 600:
            return f"{round(s / 60)}m"
        m, sec = divmod(round(s), 60)
        return f"{m}m {sec}s" if sec else f"{m}m"
    h, m = divmod(round(s / 60), 60)
    return f"{h}h {m}m" if m else f"{h}h"


def read_trace(path):
    """Last attempt of every task: {(process, tag): row}. A COMPLETED attempt wins."""
    tasks = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            name = r["name"].split(":")[-1]
            proc, _, tag = name.partition(" (")
            key = (proc, tag.rstrip(")"))
            old = tasks.get(key)
            if old is None or old["status"] not in DONE:
                tasks[key] = r
    # ABORTED tasks (killed when the run stopped) have no time: they ran from their submit
    # until the run ended: the last write of the trace (at the stop), or the latest
    # submit + duration in it
    def ts(r):
        try:
            return datetime.strptime(r["submit"], "%Y-%m-%d %H:%M:%S.%f").timestamp()
        except (KeyError, ValueError):
            return None
    ends = [ts(r) + seconds(r["duration"]) for r in tasks.values()
            if ts(r) is not None and r.get("duration", "-") != "-"] + [Path(path).stat().st_mtime]
    for r in tasks.values():
        if r["status"] == "ABORTED" and ends and ts(r) is not None:
            r["realtime"] = f"{max(ends) - ts(r):.0f}s"
    return tasks


def read_running(nflog, tasks):
    """Tasks submitted in the run of NFLOG that are not in the trace and have not
    ended: {(process, tag): row} with status RUNNING and the time run so far"""
    sub = re.compile(r"submitted process (\S+ \(.*?\)) > jobId: \S+; workDir: (\S+)")
    running = {}
    with open(nflog) as f:
        for line in f:
            m = sub.search(line)
            if not m:
                continue
            name, workdir = m.group(1).split(":")[-1], Path(m.group(2))
            proc, _, tag = name.partition(" (")
            key = (proc, tag.rstrip(")"))
            begin = workdir / ".command.begin"   # written when the job starts on its node
            if key in tasks or (workdir / ".exitcode").exists() or not begin.exists():
                running.pop(key, None)
                continue
            running[key] = {"name": name, "status": "RUNNING",
                            "realtime": f"{time.time() - begin.stat().st_mtime:.0f}s"}
    return running


def mark(state, s, limit_h):
    """Label of a time: done, still running, aborted, out of memory or not finished"""
    if state == "running":
        return f"\u2265 {fmt(s)}"
    if state == "aborted":
        return f"\u2265 {fmt(s)}"
    if state == "oom":
        return f"OOM {fmt(s)}"
    if state:
        return f"> {limit_h:g} h"
    return fmt(s)


def read_manifest(path):
    with open(path) as f:
        return {r["id"].split("_", 1)[1]: r["trait_id"] for r in csv.DictReader(f)}


def gene_count(gwas):
    m = SIZE.search(gwas)
    return int(m.group(1)) if m else None


def collect(tasks, rows, limit_s, fill_missing=False):
    """tool -> series -> [(gene_count, seconds, state)]; other steps -> [(label, s, state)].
    state: None = finished, "failed" = not finished (drawn at the limit), "running" """
    tools = {t: {s: [] for s in SERIES} for t in TOOLS}
    other = {}
    for (proc, tag), r in tasks.items():
        # FAILED with 137 = killed for memory, drawn at the time of its last attempt
        failed = ("running" if r["status"] == "RUNNING"
                  else "aborted" if r["status"] == "ABORTED" and r["realtime"] not in ("", "-")
                  else "oom" if r["status"] == "FAILED" and r.get("exit") == "137"
                  else None if r["status"] in DONE else "failed")
        s = limit_s if failed == "failed" else seconds(r["realtime"])
        h = HASH.search(f"_{tag})") or HASH.search(r["name"])
        row = rows.get(h.group(1)) if h else None
        m = ROW.match(row) if row else None
        if proc in TOOLS and m and gene_count(m.group(1)):
            tools[proc][m.group(2)].append((gene_count(m.group(1)), s, failed))
            continue
        # Everything else: keep the longest instance per process
        n, best = other.get(proc, (0, None))
        if best is None or (failed is not None, s) > (best[2] is not None, best[1]):
            best = (proc, s, failed)
        other[proc] = (n + 1, best)
    if fill_missing:
        # Every samplesheet row x tool without a trace entry: never ran to the end
        for row in set(rows.values()):
            m = ROW.match(row)
            if not (m and gene_count(m.group(1))):
                continue
            g = gene_count(m.group(1))
            for proc in TOOLS:
                if m.group(2) not in TOOL_SERIES.get(proc, SERIES):
                    continue   # the tool does not score this kind of row
                if not any(x == g for x, _, _ in tools[proc][m.group(2)]):
                    tools[proc][m.group(2)].append((g, limit_s, "failed"))
    steps = []
    for proc, (n, (_p, s, failed)) in other.items():
        label = proc.replace("_", " ")
        for a, b in WORDS.items():
            label = re.sub(rf"\b{a}\b", b, label)
        if not label.startswith("mBAT"):
            label = label[0].upper() + label[1:]
        steps.append((f"{label}" + (f"  (longest of {n})" if n > 1 else ""), s, failed))
    steps.sort(key=lambda x: x[1])
    return tools, steps


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_2)
    ax.tick_params(colors=INK_2, labelsize=8.5)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def plot(tools, steps, limit_s, limit_h, title, out):
    present = [t for t in TOOLS if any(tools[t][s] for s in SERIES)]
    if not present:
        sys.exit("ERROR: no tool tasks matched the manifest; check --manifest")
    sizes = sorted({g for t in present for s in SERIES for g, _, _ in tools[t][s]})
    all_s = [v for t in present for s in SERIES for _, v, _ in tools[t][s]]
    # The cut-off line only when a task is drawn at it
    stopped = any(f == "failed" for t in present for s in SERIES for *_, f in tools[t][s])
    running = any(f == "running" for t in present for s in SERIES for *_, f in tools[t][s])
    states = {f for t in present for s in SERIES for *_, f in tools[t][s]}
    ymin, ymax = max(1, min(all_s) / 2.5), max(all_s) * 2.5

    fig = plt.figure(figsize=(3.1 * len(present), 4.2 + 0.32 * len(steps) + 1.2))
    gs = fig.add_gridspec(2, len(present), height_ratios=[4.2, 0.32 * len(steps) + 0.6],
                          hspace=0.3, wspace=0.12)
    # The limit gets a tick only when the cut-off line is drawn
    yticks = sorted({t for t in (1, 10, 60, 300, 600, 1800, 3600, 4 * 3600, 12 * 3600, 86400)
                     + ((limit_s,) if stopped else ()) if ymin <= t <= ymax})

    for i, tool in enumerate(present):
        ax = fig.add_subplot(gs[0, i])
        style(ax)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(ymin, ymax)
        ax.set_xlim(sizes[0] / 2, sizes[-1] * 2)
        ax.xaxis.set_major_locator(FixedLocator(sizes))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([f"{g:,}" for g in sizes])
        ax.yaxis.set_major_locator(FixedLocator(yticks))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_yticklabels([fmt(t) for t in yticks] if i == 0 else [])
        if stopped:
            ax.axhline(limit_s, color=INK_2, linewidth=1, linestyle=(0, (4, 3)))
        if stopped and i == len(present) - 1:
            ax.text(ax.get_xlim()[1], limit_s * 1.12, f"{limit_h:g} h cut-off",
                    ha="right", va="bottom", fontsize=8, color=INK_2)
        ax.set_title(TOOLS[tool], fontsize=10.5, color=INK, loc="left", pad=8)
        if i == len(present) // 2:
            ax.set_xlabel("Genes in the test GWAS", fontsize=9, color=INK_2)

        for key, (label, colour, marker) in SERIES.items():
            pts = sorted(tools[tool][key])
            if not pts:
                continue
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            ax.plot(xs, ys, color=colour, linewidth=2, zorder=2)
            for x, y, failed in pts:
                ax.plot(x, y, marker=marker, markersize=8, zorder=3,
                        markerfacecolor="white" if failed else colour,
                        markeredgecolor=colour if failed else "white",
                        markeredgewidth=2 if failed else 1.5)
            # Direct label of the largest point (the scaling end), and of running points
            # (their time is still growing), above for 'all', below for 'pos'
            dy = 1.6 if key == "all" else 1 / 1.6
            # (once per run of equal labels, so neighbouring labels do not overlap)
            texts = [mark(f, y, limit_h) for _, y, f in pts]
            for j, (x, y, failed) in enumerate(pts):
                last = j == len(pts) - 1
                if last or (failed is not None and texts[j] != texts[j + 1]):
                    ax.text(x, y * dy, mark(failed, y, limit_h), fontsize=8, color=INK,
                            ha="center", va="bottom" if key == "all" else "top")

    # Legend once, above the panels
    handles = [plt.Line2D([], [], color=c, marker=m, markersize=7, linewidth=2,
                          markeredgecolor="white", label=l) for l, c, m in SERIES.values()]
    handles.append(plt.Line2D([], [], color=INK_2, marker="o", markersize=7, linewidth=0,
                              markerfacecolor="white", markeredgewidth=2,
                              label="Not finished: " + ", ".join(x for x, on in (
                                  (f"> {limit_h:g} h", stopped),
                                  ("OOM = out of memory, time of the last attempt", "oom" in states),
                                  ("\u2265 time until aborted", "aborted" in states),
                                  ("\u2265 time so far, running", running)) if on)))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.965), ncol=3,
               frameon=False, fontsize=9, labelcolor=INK)
    fig.text(0.0, 0.995, title, fontsize=13, color=INK, ha="left", va="top", weight="bold")

    # Other steps: horizontal bars
    ax = fig.add_subplot(gs[1, :])
    style(ax)
    ax.grid(True, axis="x", color=GRID)
    ax.grid(False, axis="y")
    ys = range(len(steps))
    vals = [s for _, s, _ in steps]
    ax.barh(ys, vals, height=0.62, color=[("white" if f else BAR) for *_, f in steps],
            edgecolor=[BAR] * len(steps), linewidth=[2 if f else 0 for *_, f in steps])
    ax.set_yticks(list(ys))
    ax.set_yticklabels([l for l, _, _ in steps], fontsize=8.5, color=INK)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    vmax = max(vals) if vals else 1
    ax.set_xlim(0, vmax * 1.12)
    step = next(t for t in (10, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 14400, 86400)
                if vmax * 1.12 / t <= 8)
    xt = [step * k for k in range(int(vmax * 1.12 // step) + 1)]
    ax.xaxis.set_major_locator(FixedLocator(xt))
    ax.set_xticklabels([fmt(t) for t in xt])
    for y, (_l, s, failed) in zip(ys, steps):
        ax.text(s + vmax * 0.008, y, mark(failed, s, limit_h),
                va="center", fontsize=8, color=INK)
    ax.set_title("Other steps (converters, SNP-to-gene mapping, reference panel)",
                 fontsize=10.5, color=INK, loc="left", pad=8)

    fig.savefig(out, dpi=160, bbox_inches="tight", facecolor="white")
    print(f"Wrote {out}")


def print_table(tools, limit_h):
    sizes = sorted({g for t in tools.values() for s in t.values() for g, _, _ in s})
    cols = [(g, k) for g in sizes for k in SERIES]
    print(f"{'tool':<20}" + "".join(f"{f'{g}_{k}':>13}" for g, k in cols))
    for tool, series in tools.items():
        cell = {(g, k): mark(f, s, limit_h).replace(" (running)", " run")
                for k, pts in series.items()
                for g, s, f in pts}
        print(f"{tool:<20}" + "".join(f"{cell.get(c, '-'):>13}" for c in cols))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("trace", type=Path, help="execution_trace_*.txt")
    p.add_argument("--manifest", type=Path,
                   help="magma_analyses_manifest.csv (default: <outdir>/magma/ next to pipeline_info/)")
    p.add_argument("--out", type=Path, help="output PNG (default: tool_times.png next to the trace)")
    p.add_argument("--limit-hours", type=float, default=4, help="time at which unfinished tasks are drawn (default 4)")
    p.add_argument("--fill-missing", action="store_true",
                   help="draw tool runs missing from the trace as unfinished (for a stopped run)")
    p.add_argument("--running", action="store_true",
                   help="also draw tasks still running, at the time run so far (for a live run)")
    p.add_argument("--nextflow-log", type=Path, default=Path(".nextflow.log"),
                   help="log of the run, for --running (default: ./.nextflow.log)")
    p.add_argument("--title", default="Gene-scoring tool run times")
    a = p.parse_args()

    manifest = a.manifest or a.trace.resolve().parent.parent / "magma" / "magma_analyses_manifest.csv"
    if not manifest.exists():
        sys.exit(f"ERROR: manifest {manifest} not found (pass --manifest)")
    out = a.out or a.trace.resolve().parent / "tool_times.png"
    limit_s = a.limit_hours * 3600

    tasks = read_trace(a.trace)
    if a.running:
        tasks.update(read_running(a.nextflow_log, tasks))
    tools, steps = collect(tasks, read_manifest(manifest), limit_s, a.fill_missing)
    print_table(tools, a.limit_hours)
    plot(tools, steps, limit_s, a.limit_hours, a.title, out)


if __name__ == "__main__":
    main()
