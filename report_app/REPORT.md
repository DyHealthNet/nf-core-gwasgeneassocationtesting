# Streamlit report: working notes

What was learned while building `report_app/`, so the next change does not re-discover it. Pages: Overview,
Mappings, Gene scores, Compare, Reference genes, Gene lookup, About. Data comes from the pipeline's `report_data/` (parquet).

## Running and testing

- Run: `streamlit run report_app/app.py --server.port 8501 --server.fileWatcherType poll --server.runOnSave true`
  (add `-- --data-zip <report_data.zip>` or `GWAS_REPORT_DATA=<report_data>`; reference gene lists with
  `-- --reference <file or folder>` or `GWAS_REPORT_REFERENCE`). **NFS needs the poll watcher**,
  otherwise edits are not noticed.
- The loaded bundle is cached (`st.cache_resource`, key = data folder + `meta.json` mtime + `gwasreport/data.py`
  mtime). Column formats and labels are made at load time, so a change to `data.py` must rebuild the bundle: that is
  why its timestamp is part of the key. After a change to JS (`st.html`), **reload the browser page**, not only the
  server: the old script stays installed in the open page.
- Test: `GWAS_REPORT_DATA=<report_data> python report_app/tests/smoke_test.py` (Streamlit `AppTest`, headless).
  It takes minutes with ~200 sets; for one page, copy the pattern in the test (`fresh(page)`, set
  `session_state`, `.run()`, look at `at.exception`).
- There is **no browser** on the server. AppTest cannot click Plotly or run JS. Render figures with kaleido
  (`fig.write_image`, kaleido 0.2.1) to check layout; anything involving JS, CSS or Streamlit's frontend is
  unverified until the user looks. Say so in the hand-over.

## Data model

- `bundle.runs`: one row per (GWAS x mapping x method). `bundle.dims` are the columns shown as filters, in the order
  GWAS, Method, Mapping type, Positional window, eQTL tissue, Hi-C tissue, then the parameters, TOM data.
- Display values are strings: `n/a` = the setting does not apply (positional-only has no tissue). The pipeline
  writes `none` for that in `tissue`; `_fmt` maps it to `n/a`. `tissue` / `tissue_group` are **not** dimensions any
  more: eQTL tissue and Hi-C tissue are separate because they change together per set, never one at a time.
- `n/a` is not offered as a filter choice: runs without that source pass every filter of it, and a filter with no
  value left is hidden (`filters.cascade_multi`).
- The Hi-C anchor type is tagged in the names (`HIC U0D0 Liver+exon` = promoter + exon, `... exon-only`) only when it
  differs between runs: `build_report_data.py` builds the labels without it otherwise (`drop_uniform_hic_anchor`), the
  `hic_anchor` column stays for the filters. Mixing anchors with many tissues runs past the 8 categorical colours of
  the grid labels' Hi-C tag (colours repeat), so filter to ≤ 8 Hi-C settings or switch the part colours off.
- Mapping labels are tidied on load: the Hi-C flank (`HIC U0D0 `) is dropped unless it varies between runs, and
  nMAGMA's `nMAGMA ... signifgenepairs` is cut to the tissue.

- **Mapping order** everywhere is the Overview's: `labels.order_key(label, degree=True)` = number of sources
  (the window counts as one), then which (positional, eQTL, Hi-C, TOM), then window up / down numerically, so
  U0D0, U5D5, U10D10, + eQTL, + Hi-C, + eQTL + Hi-C, + eQTL + Hi-C + TOM. Compare and Mappings follow the sidebar's
  "Sort by degree" (now on by default; off = the old positional-first-then-alphabetical); Reference comparison
  and Gene lookup's Z bars always use it. Sources are found with their own regex, since `source_parts` misses a
  name without a window ("EQTL Liver"). The Overview builds its key from the run columns, the same order.

## Z vs p

Z is `-norm.ppf(p)` in every method (MAGMA, PascalX, mBAT, baselines), so Z and p carry the same information and
rank genes identically.
- **p** for decisions and evidence: significance rule (Bonferroni / FDR / nominal / top N), sets, counts, Jaccard,
  Top-k, Manhattan / QQ (as -log10 p), tables, Gene lookup.
- **Z** for comparing runs over all genes, including the non-significant ones: Z distributions, Z scatter.
- **Rank** (Spearman): the same on Z or p; the heatmap is titled "gene rankings".
- Baseline methods derive p from the same SNP p-values, so their agreement with MAGMA is not independent evidence.

## Overview view

- The "Significant genes per run" grid is built from `st.columns`, whose `stHorizontalBlock` is `flex-wrap: wrap`:
  with many methods the fixed-width method columns (plus the hidden hover-action columns) no longer fit and a
  mapping's row broke onto two lines. The grid sets `flex-wrap: nowrap`, caps the method column width (long
  headers wrap instead), lets the name column shrink to `NAME_MIN`, and scrolls sideways (`overflow-x: auto`)
  when even that does not fit.

## Gene scores view

- Shows **one run** (`gs_run`, a run id; the Overview's method-count buttons set it). Multi-run comparison belongs
  in Compare; the old multi-select only gave tabs plus an overlaid QQ plot, and the locus section silently used the
  first pick.
- The QQ plot draws the null diagonal and its pointwise 95 % band: the k-th smallest of n null p-values is
  Beta(k, n−k+1). The report env has **no scipy**, so `plots._qq_band` samples it with numpy at ~200 log-spaced ranks
  (fixed seed). There is no overlaid QQ plot in Compare (decided against).
- No locus plots here. "Loci of the top genes" (the old `locus_section` plot of the N lowest-p genes, in
  expanders) was removed: it duplicated Gene lookup's track plot one click away, but kept only the gene's
  chromosome and at most 12 panels (so TOM/Hi-C SNPs elsewhere were missing, cf. HAPLN4), repeated one LD region
  for neighbouring top genes, and read N genes' SNPs on every rerun (expander bodies run while collapsed;
  `Bundle.gene_snps` keeps only the last gene). `plots.locus` and `locus.limit_blocks` went with it.
- AppTest: set the run with `at.selectbox[0].set_value(run_id)`, not `select_index` (that passes the formatted
  label back through `format_func` and raises KeyError).

## Compare view

- Filters default to "all", then **Confirm selection** draws the plots (the live count turns from orange to green at
  8 runs: the palette has 8 hues). `cmp_confirmed` holds the confirmed run ids; the Overview's "Compare runs" sets it.
- Set names: method first, then the mapping, then what else differs (GWAS). Order: per method / GWAS, positional-only
  mappings first (U0D0, U10D10), then those with extensions. Sidebar "Sort by degree": by number of extensions,
  eQTL before Hi-C before TOM (TOM builds on eQTL).
- Plot labels are a **grid** (`labels.grid_labels`): one monospace column per part, empty cells keep their
  separators; eQTL / Hi-C / TOM are only coloured tags, the colour says which tissue (legend annotation above every
  plot; first value of each source is blue). Tooltips carry the full name (`chart._hover_names`, `_label_hover`).
  With "Colour mapping parts" off, full names are used.
- The Mappings page names mappings the same way in the SNPs-per-gene box plot, both Jaccard heatmaps and the UpSet
  plot (grid label + legend + full-name tooltips, `naming()` in `views/mappings.py`; colours are fixed over all
  filtered mappings, grid columns and legend only list what a plot uses). With colours off: the coloured full names.
  The Jaccard heatmaps are square up to 40 mappings, capped at 760 px plot side (`heatmap(max_side=)`).
- The SNP overlap heatmap can exclude mapped gene bodies when `gene_snps.parquet` is available. It retains a SNP
  if it lies outside at least one gene it maps to (including a gene on another chromosome), then compares unique
  SNPs per mapping. Pairs with missing coordinates are excluded and counted. It streams the potentially large
  parquet file and caches the matrix per bundle and mapping selection; the first calculation can take time.
- A separate gene–SNP pair Jaccard heatmap compares assignments, with the same optional exclusion of gene bodies.
  It also requires `gene_snps.parquet`. Overlap tabs rerun on selection and only calculate the active heatmap, so
  a large pair file is not scanned just by visiting Mappings.
- Tabs use `key="cmp_tab", on_change="rerun"` so a click on a Similarity cell can switch to the Z scatter tab
  (`_cmp_goto`, set before the tabs and axis selectors exist).

## Reference genes view

- Checks mappings against a gene list from the literature (upload or paste; symbols or Ensembl ids, matched
  against the bundle's GENCODE v19 annotation, so renamed symbols such as CARMIL1 / LRRC16A end up under "not
  found"). The list lives in `session_state["ref_genes"]`, because the uploader is empty again after a page switch.
  Lists given at start (`--reference`, a file or a folder of .txt/.csv/.tsv) are offered in a select box and the
  first is loaded. Upload, paste and select box each replace the list through their `on_change`, so whichever was
  used last wins; "Clear" sets it to None (not absent), so the preset does not come back by itself.
- One GWAS and one method at a time (a list belongs to one trait; runs are only comparable within a method).
  Every mapping is compared with a **baseline** (default U10D10): *gained* = significant here and not in the
  baseline, *lost* = the reverse, both on the genes the two runs scored (significance still on each full run).
- Gained reference genes are judged against chance: expected = gained × reference share of the shared genes;
  one-sided hypergeometric p (`reference.hypergeom_sf`, log-space, since there is no scipy), not corrected for
  the number of mappings. A mapping that calls more genes always gains a few reference genes, so the count alone
  says nothing.
- Kept deliberately small: one balance plot (gained right, lost left, a tick for the expected), one table, one
  gene list that opens Gene lookup. Top-k / AUROC curves were left out as less readable than gained vs lost.
  The bar colours avoid blue / orange / green, which colour eQTL / Hi-C / TOM in the mapping names.
- Literature lists often come from earlier GWAS with positional mapping, which favours the baseline: the gained
  genes are the fairer test.

## Plotly and Streamlit limits that shaped the code

- **Tick labels have no tooltips**: left-hand names are drawn as annotations with `hovertext`. Slanted x labels keep
  plain ticks.
- **automargin ignores a monospace span** (measures the default font): margins for grid labels are set from the
  length at ~8.2 px per character (`chart._grid_margins`).
- Interior gaps cannot be sized by Plotly: the UpSet plot has a fixed width so the name gap is exact. It is computed from the longest name and the number of bars (`UPSET_MIN_WIDTH` to `UPSET_MAX_WIDTH`, 1500 px, about the content area of a wide screen); past the cap the matrix gets what the names leave.
- **Heatmap clicks are not reported** by `on_select`: `plots.heatmap(clickable=True)` lays an invisible scatter
  (one point per cell, `hoverdistance=-1`) over it.
- Square heatmap cells: `scaleanchor` + `constrain="domain"` + `constraintoward="top"` (otherwise the plot is
  centred and leaves a gap above). Height assumes a ~1500 px page.
- Legends beside a plot must not scroll: `chart._legend_room` adds figure height and bottom margin instead.
- Legend click on the coverage plot dims to 50 % instead of hiding: `gwasreport/coverage_highlight.js` uses
  `window.Plotly.restyle` and the `plotly_legendclick` events (return false cancels Plotly's default). Point traces
  carry `{colour, shape}` in `meta`, legend entries `{legend: group}`. DOM tricks on the SVG (per-point opacity,
  capturing mouse events) were unreliable; use Plotly's API.
- **Dataframes** draw only cell colours: no header colour or wrap, no underline (combining characters give broken
  lines), no HTML. Clickable columns (symbol, gene) are blue via a Styler (`labels.link_style`), selection mode
  `single-cell`; Styler refuses more than 250 000 cells, then the table is plain.
- `st.html` runs `<script>` only with `unsafe_allow_javascript=True`; sidebar switch CSS is in `app.py`.
- `st.dialog` (fullscreen) and the PNG download copy the figure after all adjustments, so they include the legend.

## Writing style for charts

Shared behaviour lives in `gwasreport/chart.py` (`chart(container, fig, ...)`): title row with download and
fullscreen, no hover toolbar, centred plot, top margin for legends. New plots should go through it.
