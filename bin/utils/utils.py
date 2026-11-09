from fileinput import filename
from pathlib import Path
from typing import Dict, Union, List, Optional
import pandas as pd
import yaml
import numpy as np

# Human-readable labels for the gene-scoring tools. Gene-score result files are
# named ``<tool>_<hash>.genes.out`` where ``<hash>`` is shared across tools for a
# given (trait x mapping) combination, so the tool can be recovered from the
# filename prefix.
TOOL_LABELS = {
    'magma': 'MAGMA',
    'baseline': 'Mean-SNP-p baseline',
    'pascalx': 'PascalX',
    'mbat': 'mBAT-combo',
}

# SNP-p-value aggregation baselines. Several can be enabled at once
# (params.baseline_methods), and each is reported as its own tool named
# ``baseline-<method>``. Mirrors METHODS in bin/mean_snp_pvalue.py.
BASELINE_METHOD_LABELS = {
    'meanchi2': 'Baseline mean-chi2',
    'fisher':   'Baseline Fisher',
    'minp':     'Baseline min-p (Sidak)',
    'meanp':    'Baseline mean-p',
}


def tool_label(tool: str) -> str:
    """Human-readable label for a gene-scoring tool id (the filename prefix)."""
    name = str(tool)
    if name.startswith('baseline-'):
        method = name[len('baseline-'):]
        return BASELINE_METHOD_LABELS.get(method, f'Baseline {method}')
    return TOOL_LABELS.get(name, name)


def split_tool_id(name: str):
    """Split a gene-score result id ``<tool>_<hash>`` into (tool, hash).

    Returns (None, name) if the name has no underscore.
    """
    if '_' in name:
        tool, hash_part = name.split('_', 1)
        return tool, hash_part
    return None, name


def hic_anchor_tag(metadata: Dict) -> str:
    """Name suffix for the Hi-C anchor type: '' for promoter (the default), '+exon' or ' exon-only'."""
    anchor = metadata.get('hic_anchor')
    if pd.isna(anchor) or str(anchor) in ('', 'promoter'):
        return ''
    return '+exon' if str(anchor) == 'both' else f' {anchor}-only'


def drop_uniform_hic_anchor(manifest_df: pd.DataFrame) -> pd.DataFrame:
    """Without the 'hic_anchor' column when every Hi-C run uses the same anchor type."""
    if 'hic_anchor' not in manifest_df or 'hic_file' not in manifest_df:
        return manifest_df
    hic = manifest_df['hic_file'].notna()
    if manifest_df.loc[hic, 'hic_anchor'].fillna('promoter').nunique() <= 1:
        return manifest_df.drop(columns='hic_anchor')
    return manifest_df


def build_strategy_name(metadata: Dict) -> str:
    """Build a human-readable mapping-strategy label from manifest metadata.

    Robust to columns being absent from the manifest (buildMagmaManifest only
    keeps columns that have at least one non-empty value across all rows).
    """
    parts = []
    pos_up, pos_down = metadata.get('pos_up'), metadata.get('pos_down')
    if pd.notna(pos_up) and pd.notna(pos_down):
        parts.append(f"U{int(pos_up / 1000)}D{int(pos_down / 1000)}")
    eqtl_tissue = metadata.get('eqtl_tissue')
    if pd.notna(eqtl_tissue):
        parts.append(f"EQTL_{eqtl_tissue}")
    hic_file = metadata.get('hic_file')
    if pd.notna(hic_file):
        hic_up = metadata.get('hic_up')
        hic_down = metadata.get('hic_down')
        hic_up = int(hic_up / 1000) if pd.notna(hic_up) else 0
        hic_down = int(hic_down / 1000) if pd.notna(hic_down) else 0
        clean = str(hic_file).replace('_hic', '').replace('hic_', '')
        parts.append(f"HIC_U{hic_up}D{hic_down}_{clean}{hic_anchor_tag(metadata)}")
    tom_expr = metadata.get('tom_expr')
    if pd.notna(tom_expr):
        parts.append(f"TOM_{tom_expr}")
    display = '_'.join(parts).replace('_', ' ').strip()
    return display or 'unmapped'


def string_replace_multiple(s: str, substrings: list, replacement: str = '') -> str:
    """Replace multiple substrings in a string with a single replacement."""
    for substr in substrings:
        s = s.replace(substr, replacement)
    while '__' in s:
        s = s.replace('__', '_')
    return s

def write_yaml(data: Union[Dict, List[Dict], None], filenames: Union[str, List[str]]) -> Path:
    """Write data to a YAML file in the specified output directory."""
    if data is None:
        return None
    if isinstance(filenames, str):
        filenames = [filenames]
    filenames = [Path(f) for f in filenames]
    if isinstance(data, Dict):
        data = [data]
    for d, f in zip(data, filenames):
        with open(f, 'w') as file:
            yaml.dump(d, file, default_flow_style=False, sort_keys=False)
    return filenames

def map_gene_symbols(gene_ids: List[str]) -> Dict[str, Optional[str]]:
    """Map a gene ID to its gene symbol using mygene.

    Never raises: if the lookup fails (no network, unknown ids, missing 'symbol'
    column in the response) every id simply maps to None so the caller can fall
    back to raw gene ids rather than aborting the whole report.
    """
    try:
        import mygene
        mg = mygene.MyGeneInfo()
        query_results = mg.querymany(gene_ids, scopes='ensembl.gene', fields='symbol', species='human', as_dataframe=True)
    except Exception as e:
        print(f"  Warning: gene-symbol lookup failed ({e}); using raw gene ids")
        return {gene_id: None for gene_id in gene_ids}
    if 'symbol' not in getattr(query_results, 'columns', []):
        print("  Warning: gene-symbol lookup returned no 'symbol' column; using raw gene ids")
        return {gene_id: None for gene_id in gene_ids}
    gene_symbol_map = {}
    for gene_id in gene_ids:
        if gene_id in query_results.index:
            symbol = query_results.at[gene_id, 'symbol']
            if isinstance(symbol, (list, np.ndarray, pd.Series)):
                if isinstance(symbol, pd.Series):
                    symbol = symbol.iloc[0]
                else:
                    symbol = symbol[0]
            gene_symbol_map[gene_id] = symbol if pd.notna(symbol) else None
        else:
            gene_symbol_map[gene_id] = None
    return gene_symbol_map

def merge_manifest_metadata(data: Dict[str, pd.DataFrame], manifest_path: Path, id_key: str,
                            report_type: Optional[str] = None) -> Dict[str, Dict]:
    """Merge manifest metadata into gene-score / mapping dataframes.

    ``id_key`` is the manifest column used for matching:
      * ``'mapping_id'`` for annotation (.annot) files, matched directly.
      * ``'id'`` for gene-score files. Those files are named ``<tool>_<hash>``
        while the manifest id column is ``magma_<hash>``, so we match on the
        shared ``<hash>`` suffix and record which tool produced the file.

    ``report_type`` controls the ``display_name`` used as the MultiQC sample
    label: for ``'by_mapping'`` reports (mapping fixed, tools compared) the label
    is the tool name; otherwise it is the mapping-strategy label.
    """
    manifest_df = drop_uniform_hic_anchor(pd.read_csv(manifest_path))
    manifest_df['__hash'] = manifest_df['id'].astype(str).apply(lambda v: split_tool_id(v)[1]) \
        if 'id' in manifest_df.columns else None

    print('data keys:', list(data.keys()))
    data_with_metadata = {}
    for name, df in data.items():
        tool = None
        if id_key == 'id':
            tool, hash_part = split_tool_id(name)
            manifest_row = manifest_df[manifest_df['__hash'] == hash_part]
        else:
            if id_key not in manifest_df.columns:
                continue
            manifest_row = manifest_df[manifest_df[id_key] == name]

        if manifest_row.empty:
            print(f"  Warning: no manifest row found for '{name}' (id_key={id_key}); skipping")
            continue

        metadata = manifest_row.iloc[0].to_dict()
        metadata.pop('__hash', None)
        strategy_name = build_strategy_name(metadata)

        if tool is not None:
            metadata['tool'] = tool
            metadata['tool_label'] = tool_label(tool)

        if report_type == 'by_mapping' and tool is not None:
            metadata['display_name'] = metadata['tool_label']
        else:
            metadata['display_name'] = strategy_name

        data_with_metadata[name] = {'metadata': metadata, 'data': df}
        print('data:', name, '->', metadata['display_name'])

    def sort_key_func(item):
        # first low UD sums, then high UD sums, then without UD sums
        metadata = item[1]['metadata']
        eqtl_tissue = str(metadata.get('eqtl_tissue', '')).lower() if pd.notna(metadata.get('eqtl_tissue')) else "aaa"
        hic_file = str(metadata.get('hic_file', '')).lower() if pd.notna(metadata.get('hic_file')) else "aaa"

        hic_up = int(metadata.get('hic_up', 0) / 1000) if pd.notna(metadata.get('hic_up')) else -np.inf
        hic_down = int(metadata.get('hic_down', 0) / 1000) if pd.notna(metadata.get('hic_down')) else -np.inf
        hic_sum = hic_up + hic_down

        # Check for valid pos_up and pos_down
        pos_up_valid = pd.notna(metadata.get('pos_up'))
        pos_down_valid = pd.notna(metadata.get('pos_down'))
        if pos_up_valid and pos_down_valid:
            u_val = int(metadata.get('pos_up', 0) / 1000)
            d_val = int(metadata.get('pos_down', 0) / 1000)
            ud_sum = u_val + d_val
            ud_flag = 0  # valid
        else:
            ud_sum = 0
            ud_flag = 1  # invalid

        return (ud_flag, ud_sum, eqtl_tissue, hic_file, hic_sum)
    data_with_metadata = dict(sorted(data_with_metadata.items(), key=sort_key_func))
        
    return data_with_metadata