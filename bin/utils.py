from fileinput import filename
from pathlib import Path
from typing import Dict, Union, List, Optional
import pandas as pd
import yaml
import numpy as np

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
    """Map a gene ID to its gene symbol using mygene."""
    import mygene
    mg = mygene.MyGeneInfo()
    query_results = mg.querymany(gene_ids, scopes='ensembl.gene', fields='symbol', species='human', as_dataframe=True)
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

def merge_manifest_metadata(data: Dict[str, pd.DataFrame], manifest_path: Path, id_key: str) -> Dict[str, Dict]:
    """Merge manifest metadata into gene scores dataframes."""
    manifest_df = pd.read_csv(manifest_path)

    print('data keys:', list(data.keys()))
    data_with_metadata = {}
    for name, df in data.items():
        if id_key not in manifest_df.columns:
            continue
        manifest_row = manifest_df[manifest_df[id_key] == name]
        if manifest_row.empty:
            continue
        metadata = manifest_row.iloc[0].to_dict()
        display_name = []
        if not np.isnan(metadata['pos_up']) and not np.isnan(metadata['pos_down']):
            display_name.append(f"U{int(metadata['pos_up']/1000)}D{int(metadata['pos_down']/1000)}")
        if 'eqtl_tissue' in metadata and pd.notna(metadata['eqtl_tissue']):
            display_name.append(f"EQTL_{metadata['eqtl_tissue']}")
        if 'hic_file' in metadata and pd.notna(metadata['hic_file']):
            display_name.append(f"HIC_U{int(metadata['hic_up']/1000)}D{int(metadata['hic_down']/1000)}_{metadata['hic_file'].replace('_hic','').replace('hic_','')}")
        display_name = '_'.join(display_name)
        metadata['display_name'] = display_name.replace('_', ' ').strip()
        data_with_metadata[name] = {'metadata': metadata, 'data': df}
        print('data:', name, metadata['display_name'])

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