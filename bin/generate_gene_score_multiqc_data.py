#!/usr/bin/env python
"""
Generate MultiQC Custom Content files from results.

Creates YAML files that MultiQC can parse using its "custom_content" module.
Uses MultiQC's native plotting functions for consistent visualizations.

Usage:
    python generate_gene_score_multiqc_data.py --input-files file1.genes.out file2.genes.out --output-dir /path/to/output
    multiqc /path/to/output

Example:
    python generate_gene_score_multiqc_data.py --input-files *.genes.out -o ./output -f
"""

import argparse
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Union
import re
import numpy as np
import pandas as pd
import os
import glob

try:
    from .utils import string_replace_multiple, write_yaml, map_gene_symbols, merge_manifest_metadata, hic_anchor_tag
except ImportError:
    from utils import string_replace_multiple, write_yaml, map_gene_symbols, merge_manifest_metadata, hic_anchor_tag


# Report context, set once from CLI args in __main__. Each report is a single
# MultiQC run for one (trait x fixed dimension) group:
#   * 'by_tool'    -> one tool, mapping strategies compared
#   * 'by_mapping' -> one mapping strategy, scoring tools compared
REPORT_TYPE: Optional[str] = None
GROUP_LABEL: Optional[str] = None


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def parse_gene_scores(file_path: Path) -> pd.DataFrame:
    """Parse a MAGMA gene scores file (.genes.out)."""
    return pd.read_csv(file_path, sep=r'\s+', comment='#')

def _slug(text: str) -> str:
    """Filesystem/id-safe slug."""
    return re.sub(r'[^0-9A-Za-z]+', '_', str(text)).strip('_').lower() or 'group'

def get_parent_info(metadata: Dict):
    """Build the MultiQC parent-section id, name and description for this report.

    All sections within one report share a single parent so they collapse into
    one accordion whose title states the fixed dimension being held constant.
    """
    trait_id = metadata.get('trait_id', 'unknown_trait')
    trait_name = str(trait_id).replace('_', ' ').title()

    if REPORT_TYPE == 'by_tool':
        parent_id = f"{trait_id}_tool_{_slug(GROUP_LABEL)}"
        parent_name = f"{trait_name}: {GROUP_LABEL} across mapping strategies"
        parent_description = (
            f"Gene-level associations from {GROUP_LABEL} for {trait_name}, compared across "
            "SNP-to-gene mapping strategies. Includes score distributions, significance "
            "yields, coverage bias checks and pairwise agreement."
        )
    elif REPORT_TYPE == 'by_mapping':
        parent_id = f"{trait_id}_map_{_slug(GROUP_LABEL)}"
        parent_name = f"{trait_name}: {GROUP_LABEL} across scoring tools"
        parent_description = (
            f"Gene-level associations for {trait_name} under mapping strategy "
            f"'{GROUP_LABEL}', compared across gene-scoring tools (MAGMA, baseline, "
            "PascalX, mBAT-combo). Includes score distributions, significance yields "
            "and pairwise agreement between tools."
        )
    else:
        parent_id = trait_id
        parent_name = trait_name
        parent_description = (
            f"Gene-level association analysis for {trait_name}. Includes top gene "
            "rankings, significance thresholds, and coverage bias checks."
        )
    return parent_id, parent_name, parent_description


# =============================================================================
# YAML CREATION FUNCTIONS
# =============================================================================


def create_zscore_distribution_boxplot(samples_data: Dict[str, Dict], order: int = 1035) -> Dict:
    """Creates a boxplot showing the distribution of Z-statistics per strategy."""
    data = {}
    for _, sample_data in samples_data.items():
        print("Sample data:")
        print(sample_data)
        df = sample_data['data']
        metadata = sample_data['metadata']
        if 'ZSTAT' in df.columns:
            # We take a sample or the full list for the boxplot distribution
            data[metadata['display_name']] = df['ZSTAT'].dropna().tolist()

    parent_id, parent_name, parent_description = get_parent_info(next(iter(samples_data.values()))['metadata'])
    return {
        'id': f'{parent_id}_zscore_dist',
        'section_name': 'Gene Z-Score Distributions',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            'Distribution of gene Z-statistics across different mapping strategies. '
            'This visualization allows for the comparison of score distributions to detect systematic differences between strategies.'
        ),
        'plot_type': 'boxplot',
        'sort_rows': False,
        'pconfig': {
            'id': f'{parent_id}_zscore_boxplot',
            'ylab': 'Z-Statistic',
            'sort_samples': False,
        },
        'data': data
    }



def create_unique_n_bonferroni_genes_bargraph(samples_data: Dict[str, Dict], thresholds: Union[List[float], int] = [0.01, 0.05], order: int = 120) -> Dict:
    """
    Creates a bar plot showing the number of significant and non-significant genes across multiple p-value thresholds.
    """
    if isinstance(thresholds, int):
        min_p_local = {}
        for _, data in samples_data.items():
            df = data['data']
            metadata = data['metadata']
            if 'P' in df.columns:
                valid_p = df['P'][df['P'] > 0]
                if not valid_p.empty:
                    min_p_local[metadata['display_name']] = valid_p.min()
        
        if min_p_local:
            if min(min_p_local.values()) < 1e-300:
                start = 1e-300
            else:
                sorted_mins = sorted(min_p_local.values())
                start = sorted_mins[1] if len(sorted_mins) > 1 else sorted_mins[0]
                start = sorted_mins[-1]
        else:
            start = 0.05

        thresholds = list(np.linspace(start, 0.05, num=thresholds)) + [1.0]
    
    thresholds = sorted(thresholds, reverse=True)

    data_list = []      
    button_labels = []  

    for threshold in thresholds:
        label_name = f"P < {threshold:.1e}"
        button_labels.append(label_name)
        current_dataset = {}        
        for _, sample_data in samples_data.items():
            df = sample_data['data']
            metadata = sample_data['metadata']
            if 'P' in df.columns:
                if df.shape[0] == 0:
                    current_dataset[metadata['display_name']] = {
                        'Significant': 0,
                        'Non-Significant': 0
                    }
                    continue
                bonf_threshold = threshold / df.shape[0]
                total_unique_genes = df['GENE'].nunique()
                significant_genes = df[df['P'] <= bonf_threshold]['GENE'].nunique()
                non_significant_genes = total_unique_genes - significant_genes
                current_dataset[metadata['display_name']] = {
                    'Significant': int(significant_genes),
                    'Non-Significant': int(non_significant_genes)
                }
        data_list.append(current_dataset)

    parent_id, parent_name, parent_description = get_parent_info(metadata)
    return {
        'id': f'{parent_id}_significant_genes_dynamic_bonferroni',
        'section_name': 'Significant Genes Across Bonferroni Thresholds',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            'Bar graph illustrating the count of significant vs. non-significant genes at varying Bonferroni-corrected p-value thresholds. '
            'Thresholds are dynamically selected based on the distribution of p-values in the data, ranging from the most significant p-value up to 0.05. '
            'The Bonferroni correction accounts for multiple testing by adjusting the alpha level based on the number of genes tested (0.05 / N_genes). '
            'This plot assesses how sensitive the yield of significant genes is to the choice of significance cutoff across different mapping strategies.'
        ),
        'plot_type': 'bargraph',
        'sort_rows': False,
        'pconfig': {
            'id': f'{parent_id}_significant_genes_dynamic_bonferroni',
            'ylab': 'Number of Genes',
            'xlab': 'Setting',
            'data_labels': button_labels,
            'cpswitch': True,
            'sort_samples': False,
        },
        'data': data_list
    }


def create_coverage_vs_significance_plot(samples_data: Dict[str, Dict], order: int = 1040) -> Dict:
    """
    Significant genes as a function of coverage. Mimics A) from https://doi.org/10.1038/s41467-019-11174-1
    """
    def merge_intervals(intervals):
        """Calculate total non-redundant base pairs covered by all features."""
        if not intervals:
            return 0
        intervals.sort(key=lambda x: x[0])
        merged = [list(intervals[0])]
        for current in intervals[1:]:
            prev = merged[-1]
            if current[0] <= prev[1]:
                prev[1] = max(prev[1], current[1])
            else:
                merged.append(list(current))
        return sum(end - start for start, end in merged)

    def get_color(val, values):
        """Generate a color between Blue (low) and Red (high) based on value position. Split scale by len(values) stops and assign colors to its positions."""
        if not values:
            return "#337ab7"  # default blue
        values = sorted(set(values))
        min_val, max_val = values[0], values[-1]
        if max_val == min_val:
            ratio = 0.0
        else:
            ratio = (val - min_val) / (max_val - min_val)
        r = int(51 + (217 - 51) * ratio)
        g = int(122 + (83 - 122) * ratio)
        b = int(183 + (79 - 183) * ratio)
        return f"#{r:02x}{g:02x}{b:02x}"

    grouped_data = {}

    for _, data in samples_data.items():
        df = data['data']
        metadata = data['metadata']
        ud_sum = metadata.get('pos_up', 0) // 1000 + metadata.get('pos_down', 0) // 1000
        ud_sum = 0 if np.isnan(ud_sum) else ud_sum

        # 1. Calculate non-redundant coverage
        total_coverage = 0
        for chrom in df['CHR'].unique():
            intervals = df[df['CHR'] == chrom][['START', 'STOP']].values.tolist()
            total_coverage += merge_intervals(intervals)
        
        # 2. Count significant genes
        n_genes = len(df)
        bonf_threshold = 0.05 / n_genes if n_genes > 0 else 0.05
        sig_count = (df['P'] <= bonf_threshold).sum()
        
        # Remove 'U[]D[] ' prefix from display_name
        base_name = re.sub(r'^U\d+D\d+\s*', '', metadata['display_name'])
        if base_name not in grouped_data:
            grouped_data[base_name] = []
            
        grouped_data[base_name].append({
            'name': metadata['display_name'],
            'x': int(total_coverage),
            'y': int(sig_count),
            'ud_sum': ud_sum
        })

    data_list = []
    button_labels = []

    for base_name in sorted(grouped_data.keys()):
        points = grouped_data[base_name]
        if base_name == '':
            base_name = 'Positional Mapping'
            
        # Assign colors based on UD sum within the group
        ud_values = [p['ud_sum'] for p in points]
        
        final_points = []
        for p in points:
            color = get_color(p['ud_sum'], ud_values)
            final_points.append({
                'x': p['x'],
                'y': p['y'],
                'name': p['name'],
                'color': color
            })
            
        data_list.append({ base_name: final_points })
        button_labels.append(base_name)

    parent_id, parent_name, parent_description = get_parent_info(metadata)
    return {
        'id': f'{parent_id}_coverage_vs_significant_genes',
        'section_name': 'Coverage vs Significant Genes',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            "Scatterplot analyzing the relationship between the number of significant genes detected and the total genomic coverage (non-redundant base pairs) of the mapping strategy. "
            "Each point represents a specific parameter setting within a mapping strategy. "
            "Significant genes are identified using a strict Bonferroni-corrected p-value threshold of 0.05. "
            "Colors represent the total window size (Upstream + Downstream), transitioning from Blue (small window) to Red (large window). "
        ),
        'plot_type': 'scatterplot',
        'pconfig': {
            'id': f'{parent_id}_coverage_vs_significant_genes',
            'xlab': 'Total Non-Redundant Coverage (bp)',
            'ylab': 'Number of Significant Genes (Bonferroni)',
            'marker_size': 10,
            'data_labels': button_labels,
            'sort_samples': False,
        },
        'data': data_list
    }


def create_correlation_heatmap(samples_data: Dict[str, Dict], order: int = 100) -> Dict:
    """Create correlation heatmap of gene scores between samples."""
    # Use display_name for the keys
    sample_mapping = {k: v['metadata']['display_name'] for k, v in samples_data.items()}
    sample_display_names = list(sample_mapping.values())
    
    score_matrix = pd.DataFrame()
    
    for _, data in samples_data.items():
        df = data['data']
        display_name = data['metadata']['display_name']
        if 'ZSTAT' in df.columns and 'GENE' in df.columns:
            score_matrix[display_name] = pd.to_numeric(df.set_index('GENE')['ZSTAT'], errors='coerce')
    
    corr_matrix = score_matrix.corr()
    
    heatmap_data = {}
    for sample1 in sample_display_names:
        for sample2 in sample_display_names:
            heatmap_data.setdefault(sample1, {})[sample2] = float(corr_matrix.at[sample1, sample2])
    
    parent_id, parent_name, parent_description = get_parent_info(next(iter(samples_data.values()))['metadata'])
    return {
        'id': f'{parent_id}_correlation_heatmap',
        'section_name': 'Gene Score Correlation Heatmap',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            "Pairwise Pearson correlation coefficients of gene Z-statistics between all samples. "
            "High correlation indicates consistent gene scoring across different mapping strategies. "
        ),
        'plot_type': 'heatmap',
        'pconfig': {
            'id': f'{parent_id}_corr_heatmap',
            'xlab': 'Samples',
            'ylab': 'Samples',
            'square': True,
            'display_values': True,
            'sort_samples': False,
        },
        'categories': sample_display_names,
        'data': heatmap_data,
    }


def create_zstat_comparison_table(samples_data: Dict[str, Dict], top_n: int = 50, p_threshold: float = 1.0, order: int = 90) -> Optional[Dict]:
    """Create a table comparing top N genes by Z-statistic across samples."""
    z_series = []
    for _, data in samples_data.items():
        df = data['data']
        sig_df = df[df['P'] <= p_threshold] if 'P' in df.columns else df
        display_name = data['metadata']['display_name']
        if 'ZSTAT' in df.columns and 'GENE' in df.columns:
            subset = pd.to_numeric(sig_df.drop_duplicates('GENE').set_index('GENE')['ZSTAT'], errors='coerce')
            z_series.append(subset.rename(display_name))

    if len(z_series) < 2:
        return None

    merged_df = pd.concat(z_series, axis=1, join='outer')
    # Deduplicate column names to avoid DataFrame.nlargest error
    merged_df = merged_df.loc[:, ~merged_df.columns.duplicated(keep='first')]
    selected_genes = set()
    for col in merged_df.columns:
        top_genes = merged_df[col].nlargest(top_n).index.tolist()
        selected_genes.update(top_genes)
    
    merged_df = merged_df.loc[list(selected_genes)]
    gene_symbols = map_gene_symbols(merged_df.index.tolist())
    merged_df['Gene Name'] = merged_df.index.to_series().map(gene_symbols)
    # put them as second column
    merged_df = merged_df.reset_index()
    merged_df = merged_df[['GENE', 'Gene Name'] + [col for col in merged_df.columns if col not in ['GENE', 'Gene Name']]]
    merged_df = merged_df.set_index('GENE')
    # set U10D10 as sorting column if it exists, otherwise first column, make sure nans are at the end
    sort_col = 'U10D10' if 'U10D10' in merged_df.columns else merged_df.columns[2] if len(merged_df.columns) > 2 else None
    if sort_col:
        merged_df = merged_df.sort_values(by=sort_col, ascending=False, na_position='last')
    
    if merged_df.empty:
        return None

    parent_id, parent_name, parent_description = get_parent_info(next(iter(samples_data.values()))['metadata'])
    
    return {
        'id': f'{parent_id}_zstat_comparison',
        'section_name': 'Z-Statistic Comparison Table',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            f"Table listing the top {top_n} genes with the highest Z-statistics for every mapping strategy. "
            "Z-statistics assume a derived standardized signal strength for cross-study comparison. "
            "Sort rows by clicking on the desired column header. "
        ),
        'plot_type': 'table',
        'pconfig': {
            'id': f'{parent_id}_zstat_table',
            'col1_header': 'Gene ID',
        },
        'sort_rows': False,
        'data': merged_df.to_dict(orient='index')
    }


def create_zstat_comparison_scatterplot_tabs(samples_data: Dict[str, Dict], order: int = 80) -> Optional[Dict]:
    """
    Generates a SINGLE scatterplot configuration with SWITCHABLE data sets (Buttons).
    Groups samples by strategy and compares different window sizes.
    """

    # Group samples by strategy (everything except pos_up/pos_down)
    grouped_samples = {}
    
    for key, sample_data in samples_data.items():
        metadata = sample_data['metadata']
        
        # Create a signature for the strategy
        strategy_parts = []
        if pd.notna(metadata.get('eqtl_tissue')):
            strategy_parts.append(f"EQTL {metadata['eqtl_tissue']}")
        if pd.notna(metadata.get('hic_file')):
            h_up = int(metadata.get('hic_up', 0)/1000) if pd.notna(metadata.get('hic_up')) else 0
            h_down = int(metadata.get('hic_down', 0)/1000) if pd.notna(metadata.get('hic_down')) else 0
            hic_name = metadata['hic_file'].replace('_hic', '') + hic_anchor_tag(metadata)
            strategy_parts.append(f"HIC U{h_up}D{h_down} {hic_name}")
            
        base_name = " + ".join(strategy_parts) if strategy_parts else "Positional Mapping"
        
        # Calculate window size from metadata
        u_val = int(metadata.get('pos_up', 0)) if pd.notna(metadata.get('pos_up')) else 0
        d_val = int(metadata.get('pos_down', 0)) if pd.notna(metadata.get('pos_down')) else 0
        window_size = u_val + d_val

        if base_name not in grouped_samples:
            grouped_samples[base_name] = {'keys': [], 'ranges': []}
        grouped_samples[base_name]['keys'].append(key)
        grouped_samples[base_name]['ranges'].append(window_size)

    # find key with most number of different window sizes
    most_w_key = None
    most_w_value = -1
    for key, values in grouped_samples.items():
        unique_windows = set(values['ranges'])
        current_range = len(unique_windows)
        if current_range > most_w_value:
            most_w_value = current_range
            most_w_key = key

    if most_w_value < 2:
        print("Not enough different window sizes for any strategy to create scatterplot tabs. Skip this plot.")
        return None

    # filter samples_data to only include samples with the most_w_key
    filtered_samples_data = {k: samples_data[k] for k in grouped_samples[most_w_key]['keys']}
    # sort filtered_samples_data by U+D sum (re-fetching metadata for sort)
    filtered_samples_data = dict(sorted(
        filtered_samples_data.items(),
        key=lambda x: (
            (int(x[1]['metadata'].get('pos_up', 0)) if pd.notna(x[1]['metadata'].get('pos_up')) else 0) +
            (int(x[1]['metadata'].get('pos_down', 0)) if pd.notna(x[1]['metadata'].get('pos_down')) else 0)
        )
    ))

    n_samples = len(filtered_samples_data)
    print(f"Creating scatterplots for sample pairs from base name: {most_w_key} with {n_samples} samples")
    
    data_list = []
    button_labels = []

    xi = 0
    # display name used for plot axis labels
    display_name_x = "" 

    for yi in range(xi + 1, len(filtered_samples_data)):
        sample_x_key, sample_y_key = list(filtered_samples_data.keys())[xi], list(filtered_samples_data.keys())[yi]
        
        data_x = filtered_samples_data[sample_x_key]
        data_y = filtered_samples_data[sample_y_key]
        df_x = data_x['data']
        df_y = data_y['data']
        
        display_name_x = data_x['metadata']['display_name']
        display_name_y = data_y['metadata']['display_name']
        
        if 'GENE' not in df_x.columns or 'ZSTAT' not in df_x.columns: 
            continue
        if 'GENE' not in df_y.columns or 'ZSTAT' not in df_y.columns: 
            continue

        cols = ['GENE', 'ZSTAT']
        merged = pd.merge(
            df_x[cols], 
            df_y[cols], 
            on='GENE', 
            how='inner', 
            suffixes=('_x', '_y')
        ).dropna()
        
        if merged.empty:
            continue

        pair_name = f"{display_name_x} vs {display_name_y}"
        
        # For button label, extract just the window part U..D..
        meta_y = data_y['metadata']
        u_y = int(meta_y.get('pos_up', 0)/1000) if pd.notna(meta_y.get('pos_up')) else 0
        d_y = int(meta_y.get('pos_down', 0)/1000) if pd.notna(meta_y.get('pos_down')) else 0
        button_labels.append(f"U{u_y}D{d_y}")
        
        current_dataset = {
            pair_name: merged[['ZSTAT_x', 'ZSTAT_y', 'GENE']].rename(columns={'GENE': 'name', 'ZSTAT_x': 'x', 'ZSTAT_y': 'y'}).to_dict('records')
        }
        
        data_list.append(current_dataset)

    if not data_list:
        return None

    parent_id, parent_name, parent_description = get_parent_info(next(iter(samples_data.values()))['metadata'])
    return {
        'id': f'{parent_id}_zstat_comparison_pairs',
        'section_name': 'Z-statistic Comparisons',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            "Interactive scatterplot comparing gene Z-statistics between a baseline mapping window and varying window sizes. "
            "The X-axis typically represents the smallest window size for a given strategy, serving as a baseline. "
            "The Y-axis displays Z-statistics for larger window sizes, selectable via tabs. "
            "Points falling off the diagonal indicate genes whose association strength changes as the genomic window around the gene is expanded. "
            "This visualization is useful for assessing the stability of gene scores with increasing window size. "
            "Includes only samples from the strategy with the most window size variations."
        ),
        'plot_type': 'scatterplot',
        'pconfig': {
            'id': f'{parent_id}_zstat_switched_plot',
            'xlab': f'ZSTAT {display_name_x}', 
            'ylab': 'ZSTAT selected sample',
            'data_labels': button_labels, 
            'marker_size': 4,
            'opacity': 0.6,
        },
        'data': data_list
    }


def create_pvalue_scatterplot_max_selected(samples_data: Dict[str, Dict], order: int = 70) -> Optional[Dict]:
    """
    Generates a scatterplot for the pair of samples with the MAXIMUM difference in window size.
    Plots Z-STATISTICS instead of P-values.
    """

    # Group samples by strategy
    grouped_samples = {}

    for key, sample_data in samples_data.items():
        metadata = sample_data['metadata']

        # Create a signature for the strategy
        strategy_parts = []
        if pd.notna(metadata.get('eqtl_tissue')):
            strategy_parts.append(f"EQTL {metadata['eqtl_tissue']}")
        if pd.notna(metadata.get('hic_file')):
            h_up = int(metadata.get('hic_up', 0)/1000) if pd.notna(metadata.get('hic_up')) else 0
            h_down = int(metadata.get('hic_down', 0)/1000) if pd.notna(metadata.get('hic_down')) else 0
            hic_name = metadata['hic_file'].replace('_hic', '') + hic_anchor_tag(metadata)
            strategy_parts.append(f"HIC U{h_up}D{h_down} {hic_name}")

        base_name = " + ".join(strategy_parts) if strategy_parts else "Positional Mapping"

        # Calculate window size
        u_val = int(metadata.get('pos_up', 0)) if pd.notna(metadata.get('pos_up')) else 0
        d_val = int(metadata.get('pos_down', 0)) if pd.notna(metadata.get('pos_down')) else 0
        window_size = u_val + d_val

        if base_name not in grouped_samples:
            grouped_samples[base_name] = []
        grouped_samples[base_name].append({'key': key, 'window': window_size})

    # find key with biggest ranges
    max_range_key = None
    max_range_value = -1
    max_range_pair_keys = []

    for key, values in grouped_samples.items():
        if values:
            windows = [v['window'] for v in values]
            if not windows:
                continue
            current_range = max(windows) - min(windows)
            if current_range > max_range_value:
                max_range_value = current_range
                max_range_key = key
                # Find samples corresponding to min and max window
                min_sample = min(values, key=lambda x: x['window'])
                max_sample = max(values, key=lambda x: x['window'])
                max_range_pair_keys = [min_sample['key'], max_sample['key']]

    if not max_range_pair_keys:
        return None

    sample_x_key, sample_y_key = max_range_pair_keys
    print(f"Creating scatterplot for max window difference pair: {sample_x_key} vs {sample_y_key} from strategy: {max_range_key}")

    data_x = samples_data[sample_x_key]
    data_y = samples_data[sample_y_key]
    df_x = data_x['data']
    df_y = data_y['data']

    display_name_x = data_x['metadata']['display_name']
    display_name_y = data_y['metadata']['display_name']

    # Merge on GENE and use ZSTAT
    if 'ZSTAT' not in df_x.columns or 'ZSTAT' not in df_y.columns:
        return None

    merged = pd.merge(
        df_x[['GENE', 'ZSTAT']],
        df_y[['GENE', 'ZSTAT']],
        on='GENE',
        how='inner',
        suffixes=('_x', '_y')
    ).dropna()

    merged['x'] = merged['ZSTAT_x']
    merged['y'] = merged['ZSTAT_y']

    pair_name = f"{display_name_x} vs {display_name_y}"
    data = [{'x': float(row['x']), 'y': float(row['y']), 'name': getattr(row, 'GENE', '')} for _, row in merged.iterrows()]

    parent_id, parent_name, parent_description = get_parent_info(next(iter(samples_data.values()))['metadata'])
    return {
        'id': f'{parent_id}_zstat_max_diff_comparison',
        'section_name': 'Z-Statistic Comparison (Max Diff)',
        'order': order,
        'parent_id': parent_id,
        'parent_name': parent_name,
        'parent_description': parent_description,
        'description': (
            f"Scatterplot comparing Z-statistics between the smallest and largest window sizes for strategy: {max_range_key}. "
            f"Pair: {pair_name}."
        ),
        'plot_type': 'scatterplot',
        'pconfig': {
            'id': f'{parent_id}_zstat_max_diff_plot',
            'xlab': f'ZSTAT {display_name_x}',
            'ylab': f'ZSTAT {display_name_y}',
            'marker_size': 4,
            'opacity': 0.6,
        },
        'data': {pair_name: data}
    }


def create_combined_gene_score_csv(gene_scores_data: Dict[str, Dict], output_dir: Path) -> Dict:
    """Create a combined CSV file of gene scores for all samples."""
    combined_df = pd.DataFrame()
    
    for _, sample_data in gene_scores_data.items():
        df = sample_data['data']
        metadata = sample_data['metadata']
        display_name = metadata['display_name']
        if 'GENE' in df.columns and 'ZSTAT' in df.columns and 'P' in df.columns:
            subset = df[['GENE', 'ZSTAT', 'P']].drop_duplicates('GENE').set_index('GENE')
            subset = subset.rename(columns={'ZSTAT': f"{display_name}_ZSTAT", 'P': f"{display_name}_P"})
            combined_df = combined_df.join(subset, how='outer')

    combined_csv_path = os.path.join(output_dir, 'combined_gene_scores.csv')
    combined_df.to_csv(combined_csv_path)
    print(f"Combined gene scores saved to: {combined_csv_path}")


# =============================================================================
# FILE DISCOVERY AND PROCESSING
# =============================================================================

def natural_sort_key(s):
    """Key for natural sorting (e.g., '2' < '10')."""
    return [int(text) if text.isdigit() else text.lower()
            for text in re.split('([0-9]+)', s)]


def parse_input_files(input_files: List[Path], remove_substrings: List[str] = ['.genes']) -> Dict[str, pd.DataFrame]:
    """Parse all provided input files directly (no directory search)."""
    gene_scores_data = {}
    
    for f in input_files:
        f = Path(f)
        if not f.exists():
            print(f"  Warning: File not found: {f}")
            continue
        if not f.name.endswith('.genes.out'):
            print(f"  Skipping non-.genes.out file: {f.name}")
            continue
            
        file_id = f.name.replace('.genes.out', '')
        name = string_replace_multiple(file_id, remove_substrings)
            
        if name in gene_scores_data:
            print(f"  Warning: Duplicate name {name}, skipping {f}")
            continue
        try:
            gene_scores_data[name] = parse_gene_scores(f)
            print(f"  Parsed: {f.name} -> {name}")
        except Exception as e:
            print(f"  Warning: {f}: {e}")

    return gene_scores_data


def find_and_parse_files(input_dir: Path, remove_substrings: List[str] = ['.genes']) -> Dict[str, pd.DataFrame]:
    """Find and parse all result files in a directory (legacy mode)."""
    # Find all .genes.out files in the directory
    input_files = list(input_dir.rglob("*.genes.out"))
    print(f"Found {len(input_files)} .genes.out files in {input_dir}")
    return parse_input_files(input_files, remove_substrings)


def write_multiqc_files(output_dir: Path, gene_scores_data: Dict[str, Dict],
                        report_type: Optional[str] = None) -> List[Path]:
    """Write all MultiQC custom content files.

    Plots that only make sense when the mapping window varies (coverage-vs-
    significance, window-size scatterplots) are skipped for 'by_mapping' reports,
    where the mapping is held constant and only the scoring tool varies.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    files = []

    # Gene score plots
    if gene_scores_data is None or len(gene_scores_data) == 0:
        print("No gene scores data provided for MultiQC file generation.")
        return files

    # Plots relevant to every report type (comparing whatever the samples are).
    files.extend(write_yaml(create_zscore_distribution_boxplot(gene_scores_data, order=1060), f'{output_dir}/zscore_distribution_boxplot_mqc.yaml') or [])
    files.extend(write_yaml(create_unique_n_bonferroni_genes_bargraph(gene_scores_data, thresholds=[0.01, 0.05], order=1050), f'{output_dir}/unique_significant_genes_mqc.yaml') or [])
    files.extend(write_yaml(create_correlation_heatmap(gene_scores_data, order=1030), f'{output_dir}/correlation_heatmap_mqc.yaml') or [])
    files.extend(write_yaml(create_zstat_comparison_table(gene_scores_data, top_n=50, order=1020), f'{output_dir}/zstat_comparison_mqc.yaml') or [])

    # Window-size-specific plots: only meaningful when the mapping strategy varies.
    if report_type != 'by_mapping':
        files.extend(write_yaml(create_coverage_vs_significance_plot(gene_scores_data, order=1040), f'{output_dir}/coverage_vs_significance_mqc.yaml') or [])
        files.extend(write_yaml(create_zstat_comparison_scatterplot_tabs(gene_scores_data, order=1010), f'{output_dir}/zstat_comparison_scatterplots_tabs_mqc.yaml') or [])
    # files.extend(write_yaml(create_pvalue_scatterplot_max_selected(gene_scores_data, order=1010), f'{output_dir}/pvalue_scatterplots_mqc.yaml') or []) # exclude for now

    # save combined gene score csv for all samples for potential downstream use
    create_combined_gene_score_csv(gene_scores_data, output_dir)

    return files


# =============================================================================
# MAIN
# =============================================================================

def generate_gene_score_data(input_files: List[Path] = None, input_dir: Path = None, output_dir: Path = None,
                             force: bool = False, manifest: Optional[Path] = None,
                             report_type: Optional[str] = None) -> int:
    """
    Generate MultiQC data files from gene score files.

    Args:
        input_files: List of .genes.out files to process (preferred)
        input_dir: Directory to search for files (legacy mode, used if input_files is None)
        output_dir: Output directory for MultiQC YAML files
        force: Overwrite existing output directory
        manifest: Path to manifest CSV file (optional)
        report_type: 'by_tool' | 'by_mapping' | None (controls sample labels and plot set)
    """
    if os.path.exists(output_dir) and not force:
        print(f"Output directory {output_dir} already exists. Use --force to overwrite.")
        return 1
    elif os.path.exists(output_dir):
        print(f"Overwriting existing output directory: {output_dir}")
        for f in os.listdir(output_dir):
            fp = os.path.join(output_dir, f)
            if os.path.isfile(fp):
                print(f"  Removing file: {fp}")
                os.remove(fp)
            elif os.path.isdir(fp):
                import shutil
                shutil.rmtree(fp)

    # Parse input files
    if input_files is not None and len(input_files) > 0:
        print(f"Processing {len(input_files)} input files directly")
        gene_scores_data = parse_input_files(input_files)
    elif input_dir is not None:
        print(f"Searching for files in: {input_dir}")
        gene_scores_data = find_and_parse_files(input_dir)
    else:
        print("Error: Either --input-files or --input-dir must be provided.")
        return 1

    if len(gene_scores_data) == 0:
        print("No files found!")
        return 1

    gene_scores_data = merge_manifest_metadata(gene_scores_data, manifest, 'id', report_type=report_type)

    if len(gene_scores_data) == 0:
        print("No gene-score files could be matched to the manifest!")
        return 1

    print(f"\nGenerating MultiQC files in: {output_dir}")
    files = write_multiqc_files(output_dir, gene_scores_data, report_type=report_type)

    print(f"\nCreated {len(files)} files:")
    for f in files:
        print(f"  - {f.name}") if f else None

    return 0
    
def run_multiqc_report(output_dir: Path, config: Optional[Path] = None) -> int:
    print("\nRunning MultiQC...")
    subprocess.run(['multiqc', str(output_dir), '--force', '-o', str(output_dir / 'report'), '-n', 'gene_scores_multiqc_report.html', f'-c {str(config).strip()}' if config is not None else ''])
    print("MultiQC report generated.")
    
    return 0

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Generate MultiQC Custom Content files from results.')
    
    # Input options (mutually exclusive)
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--input-files', type=Path, nargs='+', 
                            help='List of .genes.out files to process')
    input_group.add_argument('--input-dir', type=Path, 
                            help='Input directory containing result files (legacy mode)')
    
    parser.add_argument('--output-dir', '-o', type=Path, required=True, 
                       help='Output directory for MultiQC files')
    parser.add_argument('-f', '--force', action='store_true', 
                       help='Force overwrite of output directory if it exists')
    parser.add_argument('-c', '--config', type=Path, 
                       help='Path to MultiQC configuration file')
    parser.add_argument('--manifest', type=Path, required=True,
                       help='Path to magma analyses manifest CSV file (optional)')
    parser.add_argument('--report-type', choices=['by_tool', 'by_mapping'], default=None,
                       help="Report family: 'by_tool' fixes the scoring tool and compares mapping "
                            "strategies; 'by_mapping' fixes the mapping strategy and compares tools.")
    parser.add_argument('--group-label', type=str, default=None,
                       help='Human-readable label of the fixed dimension (tool or mapping strategy).')
    parser.add_argument('--run-multiqc', action='store_true',
                       help='Run MultiQC after generating files')
    args = parser.parse_args()

    # Report context consumed by get_parent_info (module-level; one report per run).
    REPORT_TYPE = args.report_type
    GROUP_LABEL = args.group_label
    
    # Handle glob patterns if input-files contains wildcards
    input_files = None
    if args.input_files:
        input_files = []
        for f in args.input_files:
            # Check if it's a glob pattern
            if '*' in str(f) or '?' in str(f):
                input_files.extend([Path(p) for p in glob.glob(str(f))])
            else:
                input_files.append(f)
    
    generate_gene_score_data(
        input_files=input_files,
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        force=args.force,
        manifest=args.manifest,
        report_type=args.report_type,
    )
    
    if args.run_multiqc:
        run_multiqc_report(args.output_dir, args.config)
