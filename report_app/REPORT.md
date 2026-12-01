# Streamlit report: working notes

What was learned while building `report_app/`, so the next change does not re-discover it. Pages: Overview,
Mappings, Gene scores, Compare, Gene lookup, Reference comparison, About. Data comes from the pipeline's `report_data/` (parquet).

## Running and testing

- Run: `streamlit run report_app/app.py --server.port 8501 --server.fileWatcherType poll --server.runOnSave true`
  (add `-- --data-zip <report_data.zip>` or `GWAS_REPORT_DATA=<report_data>`; reference gene lists with
  `-- --reference <file or folder>` or `GWAS_REPORT_REFERENCE`). **NFS needs the poll watcher**,
  otherwise edits are not noticed.
- The loaded bundle is cached (`st.cache_resource`, key = data folder + mtime of `meta.json` and every `*.parquet` +
  `gwasreport/data.py` mtime). The key must not start with `_`: Streamlit leaves `_`-arguments out of the hash (that
  bug kept old data after a rebuild until 2026-11-16). View caches that take `_bundle` also take `bundle.revision`
  (the same key, `::coding` added for the coding-only bundle). Column formats and labels are made at load time, so a change to `data.py` must rebuild the bundle: that is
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

- **Order** (built 2026-11-12 on request, replacing `labels.order_key` and the sidebar's "Sort by degree"; all in
  `gwasreport/order.py`, computed once per bundle from the run columns, not from the names). The sidebar's
  "Visualisation" section (drawn by `app.py` on every page) chooses the **global order** in two steps:
  - *Order mappings by*: **Extensions** (the default, user's choice 2026-11-12: positional only, + eQTL, + Hi-C,
    + eQTL + Hi-C, + eQTL + TOM, + eQTL + Hi-C + TOM; within each by window up / down; ties by tissue group),
    **Samplesheet** (a mapping stands at its first row; only offered when the bundle has it), **Mapping size**
    (fewest gene–SNP pairs first).
  - *Group mappings by*: none, **Tissue** (positional-only first, then one block per tissue group) or
    **Positional window** (one block per window, smallest first; mappings without a window last, confirmed by
    the user), or **Method** (since 2026-11-16, user's idea: only lists of runs get one block per method, e.g.
    all MAGMA sets by mapping size, then all PascalX sets; lists of mappings ignore it; `sort_runs` moves "method"
    to the front of its levels). One grouping at a time, so Method cannot be combined with Tissue / Window.
  Every list and plot uses it (`order.rank` / `sort_ids` / `sort_labels` / `sort_runs`), including the Overview's
  "All runs" table and grid, the Gene scores run box, Gene lookup's heatmap (was alphabetical) and Z bars, the
  Reference coverage dots and mapping-baseline box. **GWAS** follow the samplesheet (first row), else alphabetical;
  **methods** a fixed order: MAGMA, PascalX, mBAT-combo, mBAT, fastBAT, VEGAS2, other methods, baselines (`order.method_key`; mBAT and fastBAT are the parts of mBAT-combo, `--run_mbat` / `--run_fastbat`, since 2026-11-13).
- **Per-plot override** (`order.plot_order` / `order_choice` + `apply_order`): a selectbox "Order" above a plot,
  "Global (sidebar order)" by default (a fixed label: a label that changed with the sidebar, "Global (Extensions,
  grouped by tissue)", made Streamlit lose the choice; the current global order is in the tooltip), else the
  plot's metric (largest first; ties and missing values in global order) or a
  clustering. Overview grid: significant genes, mean over the methods shown or one method; Mappings box: median SNPs
  per gene (replaced the "by median" toggle); Mappings overlap heatmaps: clustering of that matrix; Compare: bar
  chart (significant genes), each similarity heatmap in its own tab with its own order (clustering on Jaccard or Spearman), Z boxes
  (median Z); Reference coverage dots: mean coverage or one method's (replaced "Order by coverage"); Gene lookup:
  Z bars (Z), heatmap (mean −log10 p or one method). Clustering is average linkage on 1 − similarity in numpy
  (no scipy in the report env), clusters joined at their closest ends.
- **Tissue groups without a tissue map** (`order.tissue_groups`; the user wanted no tissue map). Settings are the
  eQTL tissue, Hi-C file and TOM data (the Hi-C anchor does not make a new tissue). Criteria, each only for what
  the earlier ones left without a partner of the other source: (1) used together in a mapping, as each other's most
  frequent partner; (2) a shared word found in no other setting of either source (CamelCase split, generic words
  such as hic / gtex / expression ignored); (3) the same position in the samplesheet, only when both sources have
  the same number of settings left; (4) a group of its own. Groups are ranked by **number of GWAS using them**
  (more first, asked for: a Cortex used in 3 GWAS before one used in 1), then samplesheet, then name.
  **Groups by hand** (2026-11-12, on request, instead of a read-only table): the sidebar expander "Tissue groups"
  (always shown when there are extension settings, since groups also set the colours) is a two-column
  `st.data_editor`: setting ("eQTL · Brain Cortex", ✎ when set by hand) and its group name, editable. Typing
  another group's name moves the setting there, a new name makes a group of its own, clearing it (or typing the
  automatic name) undoes it; "Reset to automatic" clears all. Settings with the same name (case ignored) form one
  group. Stored in the plain session key `tissue_overrides` ({(column, value): name}), so it survives page
  switches, not a reload. On every edit the editor gets a new key (`tissue_editor_ver`): its row deltas refer to
  the table it was drawn with, and the rows move when groups change. Every order table is cached per override
  set (`order._cache`). Checked 2026-11-12:
  results_mbat_combo (5 tissues, 15 settings) and results_nmagma_paper_only (5 tissues) are matched completely by
  criterion 1, including PacreaticIslets ↔ TSTFF938730 (no shared word); a synthetic case without combined
  mappings matched Liver ↔ Liver_hic by word, the rest by samplesheet position, and without a samplesheet order
  left them on their own instead of guessing.
- **Colours follow the tissue order** (`labels.variant_colours` via `order.setting_rank`): per source, settings are
  numbered by tissue group rank, then GWAS count, then samplesheet. So the tissue used most is blue in every source,
  and matched settings (eQTL Brain Cortex, Hi-C DLPFC, TOM Cortex) share a colour. `mapping_styles` legends
  (Colour by / Shape by) list their values in global order too.
- **Samplesheet order in the bundle**: the workflow writes `report_order.csv` (analysis_id, sheet_row, 1-based,
  from `ch_parsed_rows.toList()`), passed only to BUILD_REPORT_DATA (`--order`); `build_report_data.py` puts
  `sheet_row` into `runs.parquet` and `mapping_stats.parquet` (a mapping: its smallest row; a repeated row: its
  first). Not a manifest column, which would change the MultiQC inputs. Older bundles have no `sheet_row`: the
  Samplesheet option is hidden there and the tissue matching skips criterion 3.
- Order affects results in Compare's ΔZ, which is now **independent of the order**: see Compare view.
- **Mapping labels are unique per mapping** (`build_report_data.unique_mapping_labels`, 2026-11-16, Codex H8):
  views key dicts, pivots and plot data by `mapping_label`, so two mappings that differ only in a setting the label
  leaves out (eQTL p 0.05 vs 0.01) overwrote each other. They now get the differing settings appended
  (`U0D0 EQTL Cortex (eqtl_pval 0.01)`, else the mapping id). `source_parts` then reads the suffix as part of the
  last source's detail, which gives the two their own colours. Bundles built before keep the old labels.
- **SNP positions**: the locus code reads chr / pos from `CHR:POS:...` ids. Ids without a position (rsIDs) come
  from `snp_positions.parquet` (BIM chr / pos of the mapped non-coordinate SNPs, only written when there are some;
  `Bundle.snp_coords`, passed as `lookup` to `locus.snp_positions`). Before 2026-11-16 such SNPs were dropped silently.
- A run whose `.genes.out` has no genes is in `runs` but not in `run_index`; `Bundle.run_scores` returns an empty
  frame for it (was KeyError).

## Z vs p

Z is `-norm.ppf(p)` in every method (MAGMA, PascalX, mBAT, baselines), so Z and p carry the same information and
rank genes identically.
- **p** for decisions and evidence: significance rule (Bonferroni / FDR / nominal / top N), sets, counts, Jaccard,
  Top-k, Manhattan / QQ (as -log10 p), tables, Gene lookup.
- **Z** for comparing runs over all genes, including the non-significant ones: Z distributions, Z scatter.
- **Rank** (Spearman): the same on Z or p; the heatmap is titled "gene rankings".
  `stats.spearman` ranks each pair within its shared genes up to 40 sets (`EXACT_SPEARMAN_MAX`); beyond, it
  takes Pearson of each set's own ranks over the shared genes (matrix products). 2026-11-16, `results_mbat_combo`
  (308 runs, 54,879 genes, 18 % NaN, 215 distinct gene sets): exact took 429 s (Compare "Confirm selection" timed
  out in the smoke test), the fast path 2.4 s; on every 8th set (39) its largest deviation from exact was 0.005
  (median 0.0003). It is less exact when two sets share only a small part of their genes (validation.md 1f M8).
  With that, "Confirm selection" over all 308 runs still took 122 s; then 62 s after: row-label annotations
  (`chart._label_hover`, UpSet names) added in one `update_layout` instead of one `add_annotation` each (Plotly
  copies every annotation per call: 30 s + 7.5 s), the gene table's CSV built only on download (11.5 s), and
  `Bundle._gene_loci` indexed once for `run_coverage` (8 s). Use one `update_layout` for many annotations.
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

## Gene lookup: track plot

- Top of the page (`locus_ui.track_section`): the gene's Z in every mapping of one GWAS for one method
  (`plots.gene_z_bars`), below it the full-width **track plot** of one mapping (`plots.locus_tracks`).
  A click on a bar shows that mapping in the track plot: it is parked in `<key>_goto` and set before the selectbox exists
  (a widget's state cannot change after it is drawn), and the bar chart's key contains the shown mapping, so a
  stale selection never resets the selectbox. The older locus plot (`locus_section`, −log10 p on y) was removed
  from this page: the track plot shows the same p plot, and its own "GWAS · mapping"
  selector defaulted to the first mapped run, not the one shown above, so it was read as the same configuration
  (e.g. "Hi-C · 67" in the lanes, no Hi-C dot below: the plot below was a T2D eQTL mapping).
- `gene_snps.parquet` is sorted by gene within each mapping, with a plain-string gene column and 500k-row groups:
  a gene filter then reads ~1 row group per mapping (0.2–0.7 s instead of 13 s for 470 M rows). Older bundles
  scan the whole file; `Bundle.gene_snps` keeps the last gene so one page run reads it once.
- Layout, top to bottom: **−log10 p** of every linked SNP (only when the GWAS has SNP p-values), the **lanes**
  (one per mapping source, bottom-up Positional, Hi-C, eQTL, TOM, a vertical tick per SNP the source linked, the
  lane label with its SNP count), the gene (exons, strand, TSS, positional window as a grey box) with
  protein-coding neighbours, and the minimap. x is kb from the TSS in genomic orientation.
- Goal: see which SNPs each extension adds. Dots in the p plot are coloured by the **extension** that linked
  them (eQTL blue, Hi-C orange, TOM green, purple for several, grey for the positional window only), the
  colours of `labels.style_mapping`'s source parts; positional is grey here, not black, so the extensions stand
  out of the cloud of window SNPs. Extension dots are drawn last and larger. Hi-C is ticks like every other source
  (the orange region boxes, their legend entry and their minimap marks were removed on request). Ticks instead of dots in the
  lanes: dots of hundreds of SNPs merged into one smear (first version, p classes as colours).
- The Z-bar labels next to it keep the Compare/Mappings convention (tag colour = which tissue, not which source).
  Their colour legend is a markdown column left of the plot (`st.columns([1, 5], vertical_alignment="center")`,
  `labels.legend_blocks`: per source a block, its name centred above one setting per line, all blocks in one shared inline-block box so they have the same width and the squares line up; the plain
  `variant_legend` with one setting per line put the source name on the first line only, which looked odd), so it is not in the PNG / fullscreen view; the
  significant / not significant keys are a Plotly legend centred above the plot (dummy bar traces).
- No SNP p-values (meta-analyses): the p plot is left out and the lanes carry everything.
- The track plot shows **every** panel (no cap). With a cap of 8 and no SNP p-values
  (meta-analyses) the left-most panels won, so SNAP91's only Hi-C panel (2 Mb away) was dropped while the lane
  said "Hi-C · 67"; the lane counts are always over all SNPs. So the Z bars sit **above** it and the plot takes the
  full width (`TRACK_PX`). Many panels: the minimum share shrinks to 0.6/n, the gene panel to ≥ 0.18, the spacing to
  0.2/(n−1); panels under ~55 px get no tick labels (the minimap and hover remain). Over 20 panels the caption
  points to the merge slider. `locus.tss_ticks` skips the outer 10 % of a panel, where the
  labels of neighbouring panels collided.
- Neighbouring protein-coding genes are shaded by their score in the **shown run** (GWAS x mapping x the method
  of the Z bars): grey (`pal.absent`, also for unscored genes) to magenta (`pal.score`) in 6 steps
  (`plots.SCORE_SHADES`, one fill trace per shade, since a filled trace has one colour) by −log10 p, fully
  from the significance threshold of the sidebar rule (`locus_ui._score_cap`: the largest significant p of the run,
  else Bonferroni 0.05). The hover gives Z and p, or "not scored in this run".
  `pal.score` is no categorical hue on purpose: violet (`categorical[6]`) already means "several extensions" in the
  p plot. Three legend squares (not scored / halfway / threshold, with their p) sit in the legend row, so the PNG
  explains itself; a colorbar would take width from the panels.
- The track plot's legend hangs from a fixed height above the p plot (`yanchor="top"`, `y = 1 + room / plot_h`) into a
  top margin sized for its rows, estimated for a 700 px wide plot (40 px + 7 px per character per entry). Anchored
  at its bottom on the plot edge (the `base_layout` default) it wrapped on narrower screens and ran into the dots.
  On a wide screen a spare row stays empty. `chart._top_margin` adds no rows for a legend anchored at its top.
- Under the track plot a CSV download of the plotted SNPs (`locus_ui.snp_table`: snp, chr, pos, kb_from_tss,
  sources, gwas_p) of the shown mapping, from the frame the plot already loaded. It replaced the "SNPs assigned to
  …" table (mapping x SNP id over all mappings, 15k+ rows for SNAP91, no source or p): too long to read, and the
  counts are in the Mappings table. It holds every linked SNP, on all chromosomes, whatever the toggle below shows.
- **Other chromosomes**: TOM (and Hi-C) link SNPs from anywhere. They were dropped (`mapped_snps` filtered to the
  gene's chromosome), so HAPLN4 under TOM Cortex showed "TOM · 0" while TOM added 195 SNPs on chr4/11/16/20/22
  and MAGMA's p went from 7e-9 to 0.025. Now `mapped_snps(chrom=None)` returns all, spans are (chr, start, end)
  sorted by `locus.chrom_key`. The gene's chromosome is split into blocks as before; **each other chromosome is
  one panel** (its sites ± FLANK; panel width = mean width of the gene chromosome's panels; only genes holding a
  linked SNP are drawn there): clusters per chromosome gave ~260 panels for SNAP91 under TOM Cortex (15k SNPs on
  23 chromosomes) and the render hung. The minimap is one subplot per chromosome (`colspan` over its panels), with
  the chromosome as an annotation at a fixed −24 px (an axis title moved up when a part had no tick labels) and
  at least one Mb label, inset from the ends (the end labels ran into the neighbours); parts under 60 / 45 px drop
  the unit / the "chr". x ticks: kb from TSS on the gene's chromosome, Mb elsewhere. Toggle "Show all
  chromosomes" (`<key>_allchr`, default off) under the plot. Its last choice is kept in the plain session key
  `track_allchr` (page switches) and in a cookie of the same name, set by a script (`st.html(...,
  unsafe_allow_javascript=True)`) and read with `st.context.cookies` when a new session starts (reload, new tab):
  Streamlit itself cannot write browser storage. Off, only the zoomed panels of other chromosomes go
  (the gene's chromosome gets the full width); the minimap still shows every chromosome, the hidden ones as narrow
  parts without a panel (`locus_tracks(map_spans=, map_snps=)`: extra minimap-only columns whose panel-row cells are
  empty, so the panel axis numbers stay; panel and minimap x domains are then set by hand). A caption counts their
  SNPs per source.
- Panels have no numbers and cannot be zoomed (`fixedrange` on their axes); both were asked to be removed.
- Panels: the gene's block plus one per cluster of far-away linked SNPs (`locus.blocks`); the **minimap** below spans everything, and dotted lines join each block to its panel.
  The connectors are paper-coordinate shapes computed from the subplot domains; their lower end sits a fixed
  26 px under the panels (the tick labels), so it is only exact at the figure's own height.
- Data: `gene_snps.parquet` has a `source` bitmask (1 positional, 2 eQTL, 4 Hi-C, 8 TOM), worked out by the
  builder from the per-source pickles and `merged_mappings_manifest.csv`; `hic_regions.parquet` (hic_id, gene,
  chr, start, end) comes from the `SNP2GENE_HIC` process (`<hic_id>.regions.tsv`), and `mapping_stats.hic_id` links a mapping to it (the
  track plot no longer draws it). Both only with `--report_snp_lists`. Older bundles draw a single "Mapped SNPs" lane.
- SNP p-values: the converted GWAS is `<gwas_key>.pval` (MAGMA_PASCALX_BASELINE_GWAS_CONVERTER; until 2026-11 the normalised `<gwas_key>.tsv`), so the manifest has a `gwas_key` column. Before it,
  the builder looked for `<trait_id>.tsv` and found nothing. Meta-analysis rows have no key and no SNP p-values.

## Gene lookup: kept over page switches

Streamlit drops a widget's key when another page is shown, so the open gene was lost on return.
`filters.keep` copies the keys in `gene_lookup.KEPT` (query, match, GWAS, track method / mapping / merge distance) to
`_kept_<key>` at the start and end of every run; `filters.restore` puts them back when `gene_q` is missing. When another
page opens a gene (it sets `gene_q`), only the merge distance is restored and the rest follows the new gene.

## Gene lookup: suggestions

- "Genes worth a look" (`gwasreport/suggest.py`): below the empty search field, in an expander once a gene is
  shown, for the page's GWAS. Per category one `st.pills` of up to 3 genes, 4 categories side by side
  (`SUGGEST_COLS`). Only the category is named (the user wanted no numbers), its meaning is the pills' `help`.
  An inline version (bold label + underlined tertiary buttons in horizontal containers) was tried and rejected:
  the pill columns read better. A click sets `gene_q`, `lookup_match` (the Matches
  selectbox, which got a key for this) and the page's GWAS / track method / mapping in the `on_change`
  callback, i.e. before the widgets exist, then clears the pill so the same gene can be clicked again.
- Under the gene's coordinates a badge says whether it is in the reference list (green, with the weight when the
  list has a numeric `weight` column; grey when not). Same list as the suggestions (`_reference`); no badge
  without a list.
- Categories, from the scores only (no SNP files), significance = the sidebar rule, baseline methods left out
  (they re-sum the same SNP p-values): **gained by eQTL / Hi-C / TOM** (one category per source:
  significant in a mapping with it, not in the same mapping without it, i.e. same positional window and other
  extension settings, so TOM is judged against eQTL+Hi-C of that tissue; by Z gain; asked for instead of one
  "gained by an extension"), **tissue-specific** (all significant
  mappings share one tissue of a source that was also run with another tissue; tokens are the eQTL / Hi-C / TOM
  setting values, not `tissue_group`, so "eQTL Brain Cortex" and "Hi-C DLPFC" count as different tissues),
  **methods disagree** (same mapping, significant with one method, not with another; by Z difference). With a
  reference list: reference gene gained / lost / missed (never significant, closest first) and new candidate
  (not in the list, significant in ≥ half the runs). Rejected on request: "borrowed signal" (gain from far
  SNPs) and "robust everywhere".
- Each gene appears once per GWAS (reference categories are filled first); within a category one gene per
  mapping before a second, otherwise TOM Liver fills every slot for PGC.
- The reference categories are shown for every GWAS whenever a list is loaded (the user's choice; an earlier
  per-GWAS switch, on only for the GWAS the list fits best, was removed). The list is the Reference page's one,
  else the first `--reference` preset.
- One GWAS selectbox next to the search (`lookup_gwas`) drives suggestions, Z bars, track plot, heatmap and
  tables; Gene scores, Compare's Z scatter and Reference pass their GWAS when they open a gene.
- Cached with `st.cache_data` on root, number of score rows (coding-only), rule, list and `suggest.py` mtime;
  ~4 s per computation for 105 runs.

## Compare view

- Filters default to "all", then **Confirm selection** draws the plots (the live count turns from orange to green at
  8 runs: the palette has 8 hues). `cmp_confirmed` holds the confirmed run ids; the Overview's "Compare runs" sets it.
- Set names: method first, then the mapping, then what else differs (GWAS). Order: GWAS (samplesheet), then the global
  mapping order of the sidebar (see Order above), then method (fixed method order), so the methods of one mapping
  stand side by side (MAGMA U0D0 next to PascalX U0D0); "Group mappings by: Method" gives method blocks instead. Until 2026-11-16 it was method first, which put all MAGMA
  sets, then all PascalX sets in a block; changed on the user's request.
- Plot labels are a **grid** (`labels.grid_labels`): one monospace column per part, empty cells keep their
  separators; eQTL / Hi-C / TOM are only coloured tags, the colour says which tissue (legend annotation above every
  plot; colours in tissue order, the most-used tissue blue). Tooltips carry the full name (`chart._hover_names`, `_label_hover`).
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
- Jaccard and Spearman are two tabs, "Jaccard (significant genes)" and "Spearman (gene rankings)" (2026-11-16,
  user's request; before: one "Similarity" tab with both, side by side below 14 sets). Each has its own "Order"
  (`cmp_heat_jaccard_order` / `cmp_heat_rho_order`), offering both clusterings, and a caption with what it measures.
- Tabs use `key="cmp_tab", on_change="rerun"` so a click on a cell of the Jaccard or Spearman heatmap can switch to the Z scatter tab
  (`_cmp_goto`, set before the tabs and axis selectors exist).
- The gene table is the first tab (opened by default). A click on a gene opens Gene lookup in the table's first run
  (column order) that scored the gene (`open_gene`: `lookup_gwas`, `lookup_track_method`, `lookup_track_mapping`),
  so filtering to MAGMA does not open the gene under PascalX.
- UpSet "Sort by": size / **number of sets** (was "degree", renamed 2026-11-12 so it does not read like the old
  "Sort by degree" mapping order; the value passed to `stats.intersections` is still "degree").
- With exactly **two** confirmed runs the gene tables get a `ΔZ` column and the main table is sorted by |ΔZ|.
  Since 2026-11-12 (on request) ΔZ = Z of the run with **more extensions** minus Z of the one with fewer; same
  number: larger positional window minus smaller; then later minus earlier in the global order
  (`order.more_extended`). Before it was second minus first column, so a new order flipped its sign. Empty when
  one run did not score the gene. On Z, not p: p near 0
  has no usable scale. The main table still lists only genes significant in at least one run (or the search hits).
  Baseline methods floor p at 1e-300 (Z ≈ 37), so their top ΔZ values are saturation, not effect size.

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
- **Reference gene coverage overview at the top** (added 2026-11-12, on request: compare methods, e.g. whether
  MAGMA or PascalX covers more reference genes, and see everything at once). Dot plot from
  `plots.coverage_dots`: one row per mapping label, one marker per method (colour from `theme.color_map` over all
  methods, plus a distinct symbol, since scatter colours are CVD-safe for only 3 series), nudged up / down so equal
  values stay visible, on a light bar from the lowest to the highest method. One panel per GWAS (shared y, shared
  x range); GWAS and methods are multiselects, default all (also the baseline scoring methods). Chosen over stacked
  bars (coverage of methods is not additive: they find largely the same reference genes), grouped bars (3× the
  height) and a heatmap (less precise); panels over tabs, because the point is the side-by-side comparison.
  Coverage alone rewards methods that call more genes, so the hover gives the significant genes and the
  enrichment over chance (`reference.coverage`, no exact test, for speed). A click opens that GWAS and method in
  the per-method part below. It replaces the old per-method coverage bar chart in the second tab. Checked on
  results_mbat_combo (4 GWAS × 3 methods, SZDB list): 27 rows, renders cleanly; T2D rows are empty in the SCZ
  panels, so drop GWAS of other traits.
  **Three tabs, one measure each** (2026-11-16, on request; before: coverage only, a switch was turned down for
  tabs), in this order: *Enrichment* (reference genes among the significant genes / expected by chance among
  the scored genes, ×, dashed line at 1×; first because it is the fairest across methods), *Precision*
  (significant reference genes / significant genes, %) and *Coverage* (significant reference genes / matched
  reference genes, %; last, it rewards large hit lists). Each tab opens with one sentence on what its measure
  means and has its own "Order" (`ref_ov_order_<measure>`: "Mean <measure> (all points shown)" / "Mean
  <measure> · <method>"). Why: coverage rewards a method that calls many genes significant (a scoring method
  that makes almost everything significant wins); enrichment corrects for that and for the number of genes a
  method scored, precision is the raw share. In Enrichment and Precision, runs with fewer than 5 significant
  genes are pale (`FEW`, `coverage_dots(fade_below=)`): a ratio of few genes is noisy. The hover shows all three.
  `coverage_dots(value=, axis_title=, unit=, chance_line=, fade_below=)`. Checked on results_mbat_combo + SZDB
  weights > 2 (2026-11-16): Baseline mean-chi2 has the highest coverage in most rows but the lowest enrichment
  (~2–5× vs ~5–12× for MAGMA / PascalX / mBAT-combo on the SCZ GWAS, precision ~2 % vs ~3–6 %), i.e. its
  coverage comes from calling many genes significant.
  Legends (2026-11-16, on request; before: over the row labels): the mapping-name colour key stands **left of
  the row labels** (`chart(..., legend_left=True)`: annotation right-aligned at the labels' left edge,
  vertically centred on the plot, text in `pal.ink` = black, was grey), lines wrapped at 40 characters; the left
  margin grows by its width, a key taller than the plot makes the figure taller (plot area unchanged). The bars
  from lowest to highest method are opaque `pal.axis` grey (was `pal.grid`, as light as the row lines, and a
  translucent grey let the row line show through). Rows are 28 px, plus 5 px per method beyond 3
  (`row_px`): checked with kaleido at 7 methods × 8 mappings × 2 GWAS, markers stay in their row, 7 distinct
  shapes and colours (8 of each exist). Checked with kaleido on results_mbat_combo + SZDB weights > 2 list. The method legend is centred over the panels. The row order is the global one by default; the
  plot's "Order" (one per tab) gives "Mean coverage (all points shown)" or "Mean coverage · <method>" (that method's coverage,
  mean over the GWAS shown in which the mapping exists; named "Coverage · <method>" until 2026-11-16, which read
  as if it were one GWAS) (replaced the "Order by coverage" toggle). A very light grey line per row (y grid, `pal.grid`, 0.5 px) ties far markers to their row label. `chart.prepare(fig, legend, …)` returns the figure as `chart` shows it, so the layout can be
  checked with kaleido outside Streamlit.
  Not built yet (deferred by the user): a "consistent gains" block, i.e. genes gained by an extension across
  methods and GWAS; the idea was the matched-pair definition of Gene lookup (`suggest._gained_by`).
- Wording: **"mapping baseline"**, never plain "baseline", for the mapping others are compared with, because the
  baseline *scoring methods* (fisher / minp / meanchi2) are a different thing. Tabs: "Mapping comparison" (first) /
  "Against a mapping baseline" (2026-11-16, on request: swapped, and "Each mapping alone" renamed).
- Below the overview, one GWAS and one method at a time (a list belongs to one trait; runs are only comparable
  within a method). Every mapping is compared with a **mapping baseline** (default: the positional-only mapping
  with the smallest window, so U0D0 when there is one; until 2026-11-16 fixed U10D10): *gained* = significant here and not in the
  baseline, *lost* = the reverse, both on the genes the two runs scored (significance still on each full run).
  The mapping-baseline selector and Gene gain/loss table are in the "Against a mapping baseline" tab; the
  independent comparison is in "Mapping comparison" (its coverage bars moved to the overview at the top). Coverage labels use the same coloured mapping grid as Compare;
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
  switch, streamlit#11920), which made labels white and invisible. (Since 2026-11-16 the app has no dark mode at
  all, see "Light mode only", so this caution is no longer needed.) Neutral parts are `pal.muted` (same in both
  palettes) and annotation text takes Streamlit's Plotly theme colour. Other plots still use `base_layout`'s
  theme-dependent grid / font colours. Legend entries are dummy traces, so colour and shape
  are explained on their own. At most 5 labels, placed with a rough pixel-box overlap check (Plotly has no label
  repel); the rest only in the tooltip. A click on a point selects that mapping in the gene list (a new click
  only: the old selection comes back on every rerun).
- Literature lists often come from earlier GWAS with positional mapping, which favours the baseline: the gained
  genes are the fairer test.

## Plotly and Streamlit limits that shaped the code

- **Light mode only** (2026-11-16, user's decision: "there should be no light and dark mode"):
  `.streamlit/config.toml` sets `[theme] base = "light"` and `theme.palette()` always returns `LIGHT` (the DARK
  palette was removed). Reason: `st.context.theme` reported dark on the user's light page, so `palette()` gave
  the dark palette there: white legend text, near-black row lines (`pal.grid` #2c2c2a) on the Reference coverage
  plot.

- **Tick labels have no tooltips**: left-hand names are drawn as annotations with `hovertext`. Slanted x labels keep
  plain ticks.
- **automargin ignores a monospace span** (measures the default font): margins for grid labels are set from the
  length at ~8.2 px per character (`chart._grid_margins`).
- Interior gaps cannot be sized by Plotly: the UpSet plot has a fixed width so the name gap is exact. It is computed from the longest name and the number of bars (`UPSET_MIN_WIDTH` to `UPSET_MAX_WIDTH`, 1500 px, about the content area of a wide screen); past the cap the matrix gets what the names leave.
  Name width per character: monospace grid labels ~7.2 px at 12 px (7.6 used, wider fallback fonts exist),
  proportional names ~5.8 px measured on Streamlit's sans font (6.2 used), plus 24 px (`plots.upset`).
- **Heatmap clicks are not reported** by `on_select`: `plots.heatmap(clickable=True)` lays an invisible scatter
  (one point per cell, `hoverdistance=-1`) over it.
- Square heatmap cells: `scaleanchor` + `constrain="domain"` + `constraintoward="top"` (otherwise the plot is
  centred and leaves a gap above). Height assumes a ~1500 px page.
  2026-11-16, Compare › Similarity, 24 sets (8 mappings × MAGMA / PascalX / mBAT-combo): the user saw the
  heatmap tiny (~300 px plot side, cut-off axis frame, thinned x ticks) on a wide page. The figure the app sends
  is fine: the same spec (AppTest, `results_nmagma_paper_only`) rendered with kaleido at 1600 px fills the
  width. So it is a browser-side layout (suspected: Plotly laid out at a narrow width, e.g. while the tab
  mounted). The user then saw the right size: it takes a moment until the plot scales to the page. No fix needed.
- Row labels of bars / heatmaps / boxes with full-name hovers are annotations (`chart._label_hover`); they take
  the y axis tick colour (`muted`), like the column tick labels (until 2026-11-16 `ink_secondary`, darker).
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

## Reference comparison: chance band

One grey band for all points is only exact when they share the gene pool (`total` and reference hits). Otherwise
it is the band of the median pool, labelled "range of chance (90 %, median gene pool)" (2026-11-16, Codex M21);
each point's tooltip p-value uses its own pool. Draws are capped at the pool size.

## Writing style for charts

Shared behaviour lives in `gwasreport/chart.py` (`chart(container, fig, ...)`): title row with download and
fullscreen, no hover toolbar, centred plot, top margin for legends. New plots should go through it.
