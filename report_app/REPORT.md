# Streamlit report: working notes

What was learned while building `report_app/`, so the next change does not re-discover it. Pages: Overview,
Mappings, Gene scores, Compare, Gene lookup, Reference comparison, About. Data comes from the pipeline's `report_data/` (parquet).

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

## Reference comparison view

- Checks mappings against a gene list from the literature (upload or paste; symbols or Ensembl ids, matched
  against the bundle's GENCODE v19 annotation, so renamed symbols such as CARMIL1 / LRRC16A end up under "not
  found"). The list lives in `session_state["ref_genes"]`, because the uploader is empty again after a page switch.
  Lists given at start (`--reference`, a file or a folder of .txt/.csv/.tsv) are offered in a select box and the
  first is loaded. Upload, paste and select box each replace the list through their `on_change`, so whichever was
  used last wins; "Clear" sets it to None (not absent), so the preset does not come back by itself.
  A CSV / TSV with a numeric `weight` column also shows reference weights in Gene Gain/Loss; weights are matched
  by the same symbol / Ensembl rules as the list, and duplicate entries keep the first numeric weight. Pasted and
  unweighted lists do not show the column. Weights do not affect significance or the comparison statistics.
- The cached summary takes the mtime of `reference.py` as an extra key (like the bundle cache with `data.py`):
  `st.cache_data` hashes only the cached function's own code, so after a change to `summary` a running server
  returned the old table (KeyError on a new column).
- One GWAS and one method at a time (a list belongs to one trait; runs are only comparable within a method).
  Every mapping is compared with a **baseline** (default U10D10): *gained* = significant here and not in the
  baseline, *lost* = the reverse, both on the genes the two runs scored (significance still on each full run).
  The baseline selector and Gene gain/loss table are in the With baseline tab; the independent comparison and
  coverage bars are in the Without baseline tab. Coverage labels use the same coloured mapping grid as Compare;
  positional labels use the theme's primary ink rather than the default secondary grey. Colour and shape selectors
  sit above the tabs because they apply to both scatter plots.
- Gained reference genes are judged against chance: expected = gained × reference share of the *open* genes
  (scored by both runs and not significant in the baseline: its hits can never be gained, and since they are
  rich in reference genes, counting them made expected too high and the test too conservative);
  one-sided hypergeometric p (`reference.hypergeom_sf`, log-space, since there is no scipy), not corrected for
  the number of mappings. A mapping that calls more genes always gains a few reference genes, so the count alone
  says nothing.
- Two scatter plots with the same encoding (`plots.reference_scatter` takes generic columns n / k / expected /
  p): **against a baseline** (x = genes gained, counted on the genes both runs scored) and **without a baseline**
  (x = all significant genes of each mapping, baseline included, against all genes it scored). The second was
  added because a free baseline choice changes the whole picture and mixes the window with the extension (U0D0
  extensions against U10D10). Each plot has a visible table: mapping, count, in reference, coverage,
  expected and p, sorted by reference genes beyond chance. The baseline table: gained genes, lost genes, gained in reference, lost in
  reference (separate numeric columns, side by side, so they sort), *Δ reference coverage* (first "reference coverage gain", renamed: it can be negative) = (gained − lost reference genes) / all matched reference genes, signed
  (negative when more are lost; baseline coverage + gain ≈ the mapping's coverage), expected gain, enrichment
  (gained in reference / expected gain) and p (all three for the gained genes). Enrichment was added because the
  Δ coverage rewards sheer size (random genes add ~1 % reference genes each) and p rewards it too (3000
  gained at 1.4× is "significant", 40 at 7× hardly): enrichment is the effect size, p the evidence. Both tables
  have one caption line per column below them (`small_table` keeps label and text together). +17 / −15 and +17 / −0 are different results, hence lost next to gained. Tried and
  dropped: gained reference genes over the whole list as a plain "reference coverage" (misread as "the mapping
  finds x % of the reference"), over the reference genes the baseline misses ("missed reference recovered"),
  a net column, "a / b" text columns (do not sort numerically) and a text "+x % / −y %" coverage (not liked). *Reference coverage* (Without baseline) divides by all matched
  reference genes, including those a run did not score.
  A separate horizontal bar chart shows the reference coverage for each mapping, including the baseline.
- Kept deliberately small otherwise: one gene list (symbol, in reference, both p) that opens Gene lookup. Top-k / AUROC
  curves were left out as less readable. A first version with mirrored bars (gained right, lost left) was
  replaced: "lost" is nearly the same for every mapping (mostly U10D10 vs U0D0, not the extension) and the
  expected value was only a tick. "Lost" is now only in the table.
- The scatter: x = genes gained, y = reference genes among them; grey band = central 90 % of chance
  (`reference.chance_band`, hypergeometric quantiles, so above the band = one-sided p < 0.05 as in the table),
  dashed line = expected. One band for all points, from the medians of the shared genes: each mapping really has
  its own shared set, the table's p uses the exact one. Colour and shape work as on Compare's coverage plot
  and come from the same function (`labels.mapping_styles`, moved there from `views/compare.py`): "Colour by"
  any setting that differs (default Mapping type), "Shape by" default Extension data (one shape per eQTL / Hi-C
  / TOM setting). No tissue group: it only exists with a tissue map, so it does not generalise. Above chance =
  larger (fill is taken: shapes 13–24 are the open variants, whose outline therefore has the point's colour).
  All points have the same opacity.
- The plot uses no ink / surface colours: `st.context.theme` can report dark on a light page (first load, theme
  switch, streamlit#11920), which made labels white and invisible. Neutral parts are `pal.muted` (same in both
  palettes) and annotation text takes Streamlit's Plotly theme colour. Other plots still use `base_layout`'s
  theme-dependent grid / font colours. Legend entries are dummy traces, so colour and shape
  are explained on their own. At most 5 labels, placed with a rough pixel-box overlap check (Plotly has no label
  repel); the rest only in the tooltip. A click on a point selects that mapping in the gene list (a new click
  only: the old selection comes back on every rerun).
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
