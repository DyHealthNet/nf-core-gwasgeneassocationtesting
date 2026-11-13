"""Interactive report for nf-core/gwasgeneassociationtesting.

Run:  streamlit run <app folder>/app.py -- --data <outdir>/report_data
  or: streamlit run <app folder>/app.py -- --data-zip <path>/data.zip
Add `--reference <file or folder>` to offer reference gene lists on the Reference comparison page.
"""

import sys
from pathlib import Path

import streamlit as st

sys.path.insert(0, str(Path(__file__).parent))

from gwasreport.data import coding_only, configured_data_dir, extract_upload, load_bundle  # noqa: E402
from gwasreport.filters import gene_universe_sidebar, significance_sidebar  # noqa: E402
from gwasreport.labels import visualisation_sidebar  # noqa: E402

st.set_page_config(page_title="GWAS gene association report", page_icon="🧬", layout="wide")
st.html("""<style>
[data-testid="stPlotlyChart"] { display: flex; justify-content: center; overflow-x: auto; max-width: 100%; }
[data-testid="stElementContainer"]:has([data-testid="stPlotlyChart"]) { max-width: 100%; }
[data-testid="stElementContainer"]:has([data-testid="stPlotlyChart"]) { margin-left: auto; margin-right: auto; }
[data-testid="stDialog"] div[role="dialog"] { width: 94vw; max-width: 94vw; }
/* sidebar switches: the knob centred on the text, the "?" right behind the text instead of at the far edge */
[data-testid="stSidebar"] [data-testid="stCheckbox"] label[data-baseweb="checkbox"] { align-items: center !important; justify-content: flex-start !important; }
[data-testid="stSidebar"] [data-testid="stCheckbox"] [data-testid="stWidgetLabel"] { width: auto !important; flex: 0 1 auto !important; justify-content: flex-start !important; gap: .3rem; }
[data-testid="stSidebar"] [data-testid="stCheckbox"] [data-testid="stTooltipIcon"] { margin-left: 0 !important; }
</style>""")


def bundle_source():
    """Pick the data folder: configured path, or an uploaded bundle .zip."""
    configured = configured_data_dir()
    with st.sidebar.expander("Data source", expanded=configured is None):
        upload = st.file_uploader("Upload a report_data .zip", type="zip",
                                  help="Zip the pipeline's report_data/ folder to open it here.")
        if upload is not None:
            try:
                return extract_upload(upload.getvalue())
            except ValueError as err:
                st.error(str(err))
        if configured is not None:
            st.caption(f"Folder: `{configured}`")
    return configured


root = bundle_source()
if root is None:
    # The uploader can report nothing for one run right after a page switch; keep the folder in use.
    root = st.session_state.get("_report_root")
if root is not None:
    st.session_state["_report_root"] = root
if root is None:
    st.title("GWAS gene association report")
    st.info("No report data found. Start the app with `-- --data <outdir>/report_data`, "
            "set `GWAS_REPORT_DATA`, pass `--data-zip <path>/data.zip`, or upload a zipped "
            "`report_data/` folder in the sidebar.")
    st.stop()

try:
    bundle = load_bundle(root)
except (ValueError, OSError) as err:
    st.error(f"Could not load the report data in `{root}`: {err}")
    st.stop()

st.session_state["bundle"] = coding_only(bundle) if gene_universe_sidebar(bundle) else bundle

st.session_state["significance"] = significance_sidebar()
visualisation_sidebar(st.session_state["bundle"])  # colour switch and the global order, on every page

pages = [
    st.Page("views/overview.py", title="Overview", icon=":material/dashboard:", default=True),
    st.Page("views/mappings.py", title="Mappings", icon=":material/account_tree:"),
    st.Page("views/gene_scores.py", title="Gene scores", icon=":material/scatter_plot:"),
    st.Page("views/compare.py", title="Compare", icon=":material/join_inner:"),
    st.Page("views/gene_lookup.py", title="Gene lookup", icon=":material/search:"),
    st.Page("views/reference.py", title="Reference comparison", icon=":material/fact_check:"),
    st.Page("views/about.py", title="About", icon=":material/info:"),
]
st.navigation(pages).run()
