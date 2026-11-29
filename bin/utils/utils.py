"""Labels shared by build_report_data.py (tool and mapping names)"""
from typing import Dict

import pandas as pd

# Tool prefix of "<tool>_<hash>.genes.out" -> label
TOOL_LABELS = {
    'magma': 'MAGMA',
    'baseline': 'Mean-SNP-p baseline',
    'pascalx': 'PascalX',
    'mbat_combo': 'mBAT-combo',
    'fastbat': 'fastBAT',
    'mbat': 'mBAT',
    'vegas2': 'VEGAS2',
}

# Tool "baseline-<method>", same as METHODS in bin/mean_snp_pvalue.py
BASELINE_METHOD_LABELS = {
    'meanchi2': 'Baseline mean-chi2',
    'fisher':   'Baseline Fisher',
    'minp':     'Baseline min-p (Sidak)',
    'meanp':    'Baseline mean-p',
}


def tool_label(tool: str) -> str:
    """Human-readable label for a gene-scoring tool id (the filename prefix)"""
    name = str(tool)
    if name.startswith('baseline-'):
        method = name[len('baseline-'):]
        return BASELINE_METHOD_LABELS.get(method, f'Baseline {method}')
    return TOOL_LABELS.get(name, name)


def split_tool_id(name: str):
    """Split a gene-score result id ``<tool>_<hash>`` into (tool, hash).

    Split at the last underscore: the hash (12 hex characters) has none, the tool may
    (``mbat_combo``). Returns (None, name) if the name has no underscore
    """
    if '_' in name:
        tool, hash_part = name.rsplit('_', 1)
        return tool, hash_part
    return None, name


def hic_anchor_tag(metadata: Dict) -> str:
    """Name suffix for the Hi-C anchor type: '' for promoter (the default), '+exon' or ' exon-only'"""
    anchor = metadata.get('hic_anchor')
    if pd.isna(anchor) or str(anchor) in ('', 'promoter'):
        return ''
    return '+exon' if str(anchor) == 'both' else f' {anchor}-only'


def drop_uniform_hic_anchor(manifest_df: pd.DataFrame) -> pd.DataFrame:
    """Without the 'hic_anchor' column when every Hi-C run uses the same anchor type"""
    if 'hic_anchor' not in manifest_df or 'hic_file' not in manifest_df:
        return manifest_df
    hic = manifest_df['hic_file'].notna()
    if manifest_df.loc[hic, 'hic_anchor'].fillna('promoter').nunique() <= 1:
        return manifest_df.drop(columns='hic_anchor')
    return manifest_df


def build_strategy_name(metadata: Dict) -> str:
    """Build a human-readable mapping-strategy label from manifest metadata.

    Robust to columns being absent from the manifest (buildMagmaManifest only
    keeps columns that have at least one non-empty value across all rows)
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
