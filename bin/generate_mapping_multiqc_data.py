#!/usr/bin/env python
"""
Generate MultiQC Custom Content files from GWAS results.

Creates YAML files that MultiQC can parse using its "custom_content" module.
Uses MultiQC's native plotting functions for consistent visualizations.

Usage:
    python generate_multiqc_data.py --input-dir /path/to/gwas/results --output-dir /path/to/output
    multiqc /path/to/output

Example:
    ./data/1_unadjusted-gene-scores/ -o /nfs/home/students/l.sima/code/reports/results -f
"""

import argparse
from glob import glob
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import os

try:
    from .utils import string_replace_multiple, write_yaml, merge_manifest_metadata
except ImportError:
    from utils import string_replace_multiple, write_yaml, merge_manifest_metadata


# Optional label (typically the trait) woven into section titles so each
# per-trait mapping-overview report reads clearly. Set from CLI in __main__.
GROUP_LABEL: Optional[str] = None


def _parent_name() -> str:
    return f"Mapping Comparison — {GROUP_LABEL}" if GROUP_LABEL else "Mapping Comparison"


# =============================================================================
# PARSING FUNCTIONS
# =============================================================================


def parse_mapping_file(file_path: Path) -> pd.DataFrame:
    """Parse a MAGMA gene annotation file (.genes.annot)."""
    data = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                gene = parts[0]
                location = parts[1]
                snps = parts[2:] if len(parts) > 2 else []
                if len(snps) == 1 and ' ' in snps[0]:
                    snps = snps[0].split()
                data.append({
                    'gene': gene,
                    'location': location,
                    'snps': snps,
                    'n_snps': len(snps),
                })
    return pd.DataFrame(data)


def _load_df(data_entry) -> pd.DataFrame:
    """Helper to lazy load data if it's a path."""
    if isinstance(data_entry, (str, Path)):
        return parse_mapping_file(Path(data_entry))
    return data_entry


# =============================================================================
# YAML CREATION FUNCTIONS
# =============================================================================


def create_snp_gene_overlap_heatmap(mapping_data: Dict[str, Dict], order: int = 2010) -> List[Dict]:
    """
    Create a heatmap showing pairwise overlap between SNPs (tab1) and genes (tab2).
    Each cell (i, j) is the count of SNPs mapped to gene j in mapping i.
    """
    strategies = list(mapping_data.keys())
    gene_overlap_data = {mapping_data[s1]['metadata']['display_name']: {} for s1 in strategies}
    snp_overlap_data = {mapping_data[s1]['metadata']['display_name']: {} for s1 in strategies}
    for s1 in strategies:
        s1_name = mapping_data[s1]['metadata']['display_name']
        df1 = _load_df(mapping_data[s1]['data'])
        genes1 = set(df1['gene'].dropna().tolist())
        snps1 = set().union(*df1['snps'])
        
        for s2 in strategies:
            s2_name = mapping_data[s2]['metadata']['display_name']
            if s1 == s2:
                gene_overlap_data[s1_name][s2_name] = 100.0
                snp_overlap_data[s1_name][s2_name] = 100.0
                continue
                
            df2 = _load_df(mapping_data[s2]['data'])
            genes2 = set(df2['gene'].dropna().tolist())
            snps2 = set().union(*df2['snps'])
            
            gene_union = len(genes1.union(genes2))
            snp_union = len(snps1.union(snps2))
            
            gene_overlap = (len(genes1.intersection(genes2)) / gene_union * 100) if gene_union > 0 else 0.0
            snp_overlap = (len(snps1.intersection(snps2)) / snp_union * 100) if snp_union > 0 else 0.0
            
            gene_overlap_data[s1_name][s2_name] = round(gene_overlap, 2)
            snp_overlap_data[s1_name][s2_name] = round(snp_overlap, 2)
            
            del df2, genes2, snps2

        del df1, genes1, snps1

    plots = []
    plots.append({
        'id': 'gwas_gene_overlap_heatmap',
        'section_name': 'Pairwise Gene Overlap Heatmap',
        'order': order,
        'parent_id': 'gwas_mapping_comparison',
        'parent_name': _parent_name(),
        'parent_description': 'Comparison of different SNP-to-Gene mapping strategies.',
        'description': 'Heatmap showing pairwise overlap of genes between mapping strategies. Values represent the Jaccard similarity index (percentage of shared genes over the union of genes).',
        'plot_type': 'heatmap',
        'sort_rows': False,
        'pconfig': {
            'id': 'gwas_gene_overlap_heatmap',
            'title': 'Pairwise Gene Overlap Heatmap (%)',
            'ylab': 'Mapping Strategy',
            'xlab': 'Mapping Strategy',
            'square': True,
            'display_values': False,
            'min': 0,
            'max': 100,
        },
        'data': gene_overlap_data,
    })

    plots.append({
        'id': 'gwas_snp_overlap_heatmap',
        'section_name': 'Pairwise SNP Overlap Heatmap',
        'order': order - 1,
        'parent_id': 'gwas_mapping_comparison',
        'parent_name': _parent_name(),
        'parent_description': 'Comparison of different SNP-to-Gene mapping strategies.',
        'description': 'Heatmap showing pairwise overlap of SNPs between mapping strategies. Values represent the Jaccard similarity index (percentage of shared SNPs over the union of SNPs).',
        'plot_type': 'heatmap',
        'sort_rows': False,
        'pconfig': {
            'id': 'gwas_snp_overlap_heatmap',
            'title': 'Pairwise SNP Overlap Heatmap (%)',
            'ylab': 'Mapping Strategy',
            'xlab': 'Mapping Strategy',
            'square': True,
            'display_values': False,
            'min': 0,
            'max': 100,
        },
        'data': snp_overlap_data,
    })
    return plots



def create_snps_per_gene_boxplot(mapping_data: Dict[str, Dict], order: int = 90) -> Dict:
    """Create SNPs per gene distribution box plot."""

    plot_data = {}
    for _, sample_data in mapping_data.items():
        metadata = sample_data.get('metadata', {})
        df = _load_df(sample_data.get('data'))
        if 'n_snps' in df.columns:
            snp_counts = df['n_snps'].dropna().tolist()
            plot_data[metadata['display_name']] = snp_counts
        del df
    
    return {
        'id': 'gwas_snps_per_gene_boxplot',
        'section_name': 'SNPs per Gene Distribution',
        'order': order,
        'parent_id': 'gwas_mapping_comparison', 
        'parent_name': _parent_name(),
        'parent_description': 'Comparison of different SNP-to-Gene mapping strategies.',
        'description': 'Distribution of SNPs mapped to each gene. The x-axis is on a log scale.',
        'plot_type': 'boxplot',
        'sort_rows': False,
        'pconfig': {
            'id': 'gwas_snps_per_gene_boxplot',
            'title': 'GWAS Mapping: SNPs per Gene',
            'xlab': 'Number of SNPs per Gene',
            'cpswitch': False,
            'xlog': True,
        },
        'data': plot_data,
    }


def create_gene_snp_mapping_stats(mapping_data: Dict[str, Dict], order: int = 100) -> Dict:
    """
    Create Gene-SNP Mapping Statistics plots (like plot_n_mapped_snp.py).
    
    Returns list of plot configurations for:
    - Total SNPs per strategy
    - Genes per strategy  
    - Mean SNPs per gene
    - Summary table
    """
    stats = []
    for _, sample_data in mapping_data.items():
        metadata = sample_data.get('metadata', {})
        df = _load_df(sample_data.get('data'))
        
        all_unique_snps = set().union(*df['snps'])
        total_snps = df['n_snps'].sum()
        
        stats.append({
            'name': metadata['display_name'],
            'n_genes': len(df),
            'total_snps': int(total_snps),
            'unique_snps': int(len(all_unique_snps)),
            'mean_snps': float(df['n_snps'].mean()),
        })
        del df
    
    if not stats:
        return []

    # Plot Summary table
    plot = {
        'id': 'gwas_mapping_summary_table',
        'section_name': 'Mapping Strategy Summary',
        'order': order,
        'parent_id': 'gwas_mapping_comparison',
        'parent_name': _parent_name(),
        'parent_description': 'Comparison of different SNP-to-Gene mapping strategies.',
        'description': 'Comparison of mapping strategies.',
        'plot_type': 'table',
        'sort_rows': False,
        'pconfig': {
            'id': 'gwas_mapping_summary', 
        },
        'headers': {
            'N_Genes': {'title': 'Genes', 'format': '{:,.0f}', 'scale': 'Blues', 'placement': 1},
            'Total_SNPs': {'title': 'Total SNPs', 'format': '{:,.0f}', 'scale': 'Purples', 'placement': 2},
            'Unique_SNPs': {'title': 'Unique SNPs', 'format': '{:,.0f}', 'scale': 'Greens', 'placement': 3},
            'Mean_SNPs': {'title': 'Mean SNPs/Gene', 'format': '{:,.1f}', 'scale': 'Oranges', 'placement': 4},
        },
        'data': {s['name']: {
            'N_Genes': s['n_genes'],
            'Total_SNPs': s['total_snps'],
            'Unique_SNPs': s['unique_snps'],
            'Mean_SNPs': s['mean_snps'],
        } for s in stats},
    }
    
    return plot


# =============================================================================
# FILE DISCOVERY AND PROCESSING
# =============================================================================


def parse_input_files(input_files: List[Path], remove_substrings: List[str] = []) -> Dict[str, pd.DataFrame]:
    """Parse multiple MAGMA gene annotation files (.annot)."""
    mapping_data = {}
    for f in input_files:
        f = Path(f)
        if not f.exists():
            print(f"  Warning: File not found: {f}")
            continue
        if not f.name.endswith('.annot'):
            print(f"  Skipping non-.annot file: {f.name}")
            continue
            
        file_id = f.name.replace('.annot', '')
        name = string_replace_multiple(file_id, remove_substrings)
            
        if name in mapping_data:
            print(f"  Warning: Duplicate name {name}, skipping {f}")
            continue
        try:
            mapping_data[name] = f
            print(f"  Found: {f.name} -> {name}")
        except Exception as e:
            print(f"  Warning: {f}: {e}")

    return mapping_data


def find_and_parse_files(input_dir: Path, remove_substrings: List[str] = []) -> tuple:
    """Find and parse all GWAS result files."""
    mapping_data = {}

    # Mapping files
    for f in input_dir.rglob("*.annot"):
        name = f.stem
        name = string_replace_multiple(name, remove_substrings)
        if name in mapping_data:
            continue
        try:
            mapping_data[name] = f
            print(f"  Found: {f.name} -> {name}")
        except Exception as e:
            print(f"  Warning: {f}: {e}")
    
    return mapping_data


def write_multiqc_files(output_dir: Path, mapping_data: Dict[str, pd.DataFrame]) -> List[Path]:
    """Write all MultiQC custom content files."""
    output_dir.mkdir(parents=True, exist_ok=True)
    files = []

    # Mapping plots
    if mapping_data:
        files.extend(write_yaml(create_gene_snp_mapping_stats(mapping_data, order=2002), f"{output_dir}/gwas_mapping_summary_table_mqc.yaml"))
        files.extend(write_yaml(create_snps_per_gene_boxplot(mapping_data, order=2001), f'{output_dir}/gwas_snps_per_gene_boxplot_mqc.yaml'))
        files.extend(write_yaml(create_snp_gene_overlap_heatmap(mapping_data, order=2010), [f'{output_dir}/gwas_gene_overlap_heatmap_mqc.yaml', f'{output_dir}/gwas_snp_overlap_heatmap_mqc.yaml']))
    
    return files


# =============================================================================
# MAIN
# =============================================================================

def generate_mapping_data(input_files: List[Path] = None, input_dir: Path = None, output_dir: Path = None, force: bool = False, manifest: Optional[Path] = None) -> int:

    if os.path.exists(output_dir) and not force:
        print(f"Output directory {output_dir} already exists. Use --force to overwrite.")
        return 1
    elif os.path.exists(output_dir):
        print(f"Overwriting existing output directory: {output_dir}")
        # clear the directory
        for f in os.listdir(output_dir):
            fp = os.path.join(output_dir, f)
            if os.path.isfile(fp):
                os.remove(fp)
            elif os.path.isdir(fp):
                import shutil
                shutil.rmtree(fp)
    
    if input_files is not None and len(input_files) > 0:
        print(f"Processing {len(input_files)} input files...")
        mapping_data = parse_input_files(input_files)
    elif input_dir is not None:
        print(f"Searching for mapping files in directory: {input_dir}")
        mapping_data = find_and_parse_files(input_dir)
    else:
        print("Error: Either --input-files or --input-dir must be provided.")
        return 1
    
    if len(mapping_data) == 0:
        print("Error: No mapping files found.")
        return 1

    if manifest:
        mapping_data = merge_manifest_metadata(mapping_data, manifest, 'mapping_id')
    else:
        # Wrap paths into expected structure
        mapping_data = {
            name: {'metadata': {'display_name': name}, 'data': path}
            for name, path in mapping_data.items()
        }
    
    print(f"Found {len(mapping_data)} mapping files")
    
    if not mapping_data:
        print("No GWAS mapping files found!")
        return 1
    
    print(f"\nGenerating MultiQC files in: {output_dir}")
    files = write_multiqc_files(output_dir, mapping_data)
    
    print(f"\nCreated {len(files)} files:")
    for f in files:
        print(f"  - {f.name}")

    return 0
    
def run_multiqc_report(output_dir: Path, config: Optional[Path] = None) -> int:
    print("\nRunning MultiQC...")
    cmd = ['multiqc', str(output_dir), '--force', '-o', str(output_dir / 'report'), '-n', 'gwas_mapping_multiqc_report.html']
    if config:
        cmd.extend(['-c', str(config)])
    subprocess.run(cmd, check=True)
    print("MultiQC report generated.")

    return 0


if __name__ == '__main__':
    # --input-dir /nfs/home/students/l.sima/code/nf-core-gwasgeneassocationtesting/results/merge --output-dir /nfs/home/students/l.sima/code/nf-core-gwasgeneassocationtesting/results/multiqc_DEBUGG2 --force --run-multiqc
    parser = argparse.ArgumentParser(description='Generate MultiQC files from GWAS mapping results.')
    parser.add_argument('--input-files', type=Path, nargs='+', help='Input files with GWAS mapping results')
    parser.add_argument('--input-dir', type=Path, help='Input directories with GWAS mapping results (legacy mode)')
    parser.add_argument('-o', '--output-dir', type=Path, default=Path('multiqc_input'), help='Output directory for MultiQC files')
    parser.add_argument('-m', '--manifest', type=Path, required=True, help='Path to manifest file (optional)')
    parser.add_argument('-c', '--config', type=Path, help='Path to MultiQC configuration file')
    parser.add_argument('-f', '--force', action='store_true', help='Force overwrite of output directory if it exists')
    parser.add_argument('--group-label', type=str, default=None,
                        help='Label (typically the trait) woven into section titles.')
    parser.add_argument('--run-multiqc', action='store_true', help='Run MultiQC after generating files')
    args = parser.parse_args()

    GROUP_LABEL = args.group_label

    input_files = None
    if args.input_files:
        input_files = []
        for f in args.input_files:
            # Check if it's a glob pattern (wildcard)
            if '*' in str(f) or '?' in str(f):
                input_files.extend([Path(p) for p in glob.glob(str(f))])
            else:
                input_files.append(f)

    generate_mapping_data(input_files, args.input_dir, args.output_dir, args.force, args.manifest)
    if args.run_multiqc:
        run_multiqc_report(args.output_dir, args.config)
