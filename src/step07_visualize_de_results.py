"""
STEP 7: VISUALIZE DIFFERENTIAL EXPRESSION RESULTS (FIXED)
Create volcano plots, heatmaps, and summary statistics
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
DE_DIR = BASE / "outputs" / "06_differential_expression"
OUTPUT_DIR = BASE / "outputs" / "07_visualization"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("="*80)
print("STEP 7: VISUALIZE DIFFERENTIAL EXPRESSION RESULTS")
print("="*80)

# Load all DE results
de_files = list(DE_DIR.glob("*_DE_results.csv"))
print(f"\nFound {len(de_files)} DE result files")

def create_volcano_plot(results_df, gse_id, output_dir):
    """Create a volcano plot"""
    plt.figure(figsize=(12, 10))
    
    # Calculate -log10(p-value)
    results_df['-log10_p'] = -np.log10(results_df['p_value'].clip(lower=1e-300))
    
    # Color by significance and direction
    colors = {'Up': '#e74c3c', 'Down': '#3498db', 'NS': '#bdc3c7'}
    
    for direction, color in colors.items():
        subset = results_df[results_df['direction'] == direction]
        if len(subset) > 0:
            plt.scatter(subset['logFC'], subset['-log10_p'], 
                       c=color, label=direction, alpha=0.5, s=10)
    
    # Add threshold lines
    plt.axhline(y=-np.log10(0.05), color='black', linestyle='--', alpha=0.5, label='p=0.05')
    plt.axvline(x=0.5, color='black', linestyle='--', alpha=0.5, label='|logFC|=0.5')
    plt.axvline(x=-0.5, color='black', linestyle='--', alpha=0.5)
    
    # Labels
    plt.xlabel('log₂ Fold Change', fontsize=14)
    plt.ylabel('-log₁₀ p-value', fontsize=14)
    
    # Title with statistics
    n_sig = len(results_df[results_df['adj_p_value'] < 0.05])
    n_up = len(results_df[(results_df['adj_p_value'] < 0.05) & (results_df['logFC'] > 0.5)])
    n_down = len(results_df[(results_df['adj_p_value'] < 0.05) & (results_df['logFC'] < -0.5)])
    plt.title(f'{gse_id} - Volcano Plot\nSignificant: {n_sig} (Up: {n_up}, Down: {n_down})', fontsize=16)
    
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    
    # Save
    output_file = output_dir / f"{gse_id}_volcano.png"
    plt.savefig(output_file, dpi=300)
    plt.close()
    return output_file

def create_heatmap(df, output_dir):
    """Create a heatmap of significant genes across datasets"""
    # Filter to significant genes (adj_p < 0.05)
    sig_df = df[df['adj_p_value'] < 0.05]
    
    if len(sig_df) == 0:
        print("  No significant genes found for heatmap")
        return None
    
    # Get top 50 genes by absolute logFC
    top50 = sig_df.groupby('Probe').agg({
        'logFC': 'mean',
        'adj_p_value': 'min'
    }).sort_values('logFC', key=lambda x: x.abs(), ascending=False).head(50)
    
    # Create matrix
    heatmap_data = df[df['Probe'].isin(top50.index)].pivot_table(
        index='Probe', columns='Dataset', values='logFC', fill_value=0
    )
    
    if len(heatmap_data) > 0:
        plt.figure(figsize=(14, 12))
        sns.heatmap(heatmap_data, cmap='RdBu_r', center=0, annot=True, fmt='.2f',
                    cbar_kws={'label': 'log₂ Fold Change'},
                    xticklabels=True, yticklabels=True)
        plt.title('Top 50 Genes - Expression Pattern Across Datasets', fontsize=16)
        plt.xlabel('Dataset', fontsize=12)
        plt.ylabel('Gene/Probe', fontsize=12)
        plt.tight_layout()
        plt.savefig(output_dir / 'top_genes_heatmap.png', dpi=300)
        plt.close()
        return heatmap_data
    return None

def create_summary_plots(all_results, output_dir):
    """Create summary bar plots"""
    
    # Create summary dataframe
    summary_data = []
    for gse_id, results in all_results.items():
        n_sig = len(results[results['adj_p_value'] < 0.05])
        n_up = len(results[(results['adj_p_value'] < 0.05) & (results['logFC'] > 0.5)])
        n_down = len(results[(results['adj_p_value'] < 0.05) & (results['logFC'] < -0.5)])
        summary_data.append({
            'Dataset': gse_id,
            'Total_Genes': len(results),
            'Significant': n_sig,
            'Upregulated': n_up,
            'Downregulated': n_down,
            'Proportion_Sig': n_sig / len(results) * 100 if len(results) > 0 else 0
        })
    
    summary_df = pd.DataFrame(summary_data)
    summary_df = summary_df.sort_values('Significant', ascending=False)
    
    # Create figure
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    
    # Plot 1: Significant genes per dataset
    ax1 = axes[0, 0]
    ax1.bar(summary_df['Dataset'], summary_df['Significant'], color='steelblue')
    ax1.set_xlabel('Dataset', fontsize=12)
    ax1.set_ylabel('Number of Significant Genes', fontsize=12)
    ax1.set_title('Significant Genes per Dataset (p < 0.05)', fontsize=14)
    ax1.tick_params(axis='x', rotation=45)
    ax1.grid(True, alpha=0.3)
    
    # Plot 2: Up vs Down
    ax2 = axes[0, 1]
    x = np.arange(len(summary_df))
    width = 0.35
    ax2.bar(x - width/2, summary_df['Upregulated'], width, label='Upregulated', color='#e74c3c')
    ax2.bar(x + width/2, summary_df['Downregulated'], width, label='Downregulated', color='#3498db')
    ax2.set_xlabel('Dataset', fontsize=12)
    ax2.set_ylabel('Number of Genes', fontsize=12)
    ax2.set_title('Up vs Down Regulated Genes', fontsize=14)
    ax2.set_xticks(x)
    ax2.set_xticklabels(summary_df['Dataset'], rotation=45)
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # Plot 3: Proportion significant
    ax3 = axes[1, 0]
    ax3.bar(summary_df['Dataset'], summary_df['Proportion_Sig'], color='green')
    ax3.set_xlabel('Dataset', fontsize=12)
    ax3.set_ylabel('% of Genes Significant', fontsize=12)
    ax3.set_title('Proportion of Significant Genes', fontsize=14)
    ax3.tick_params(axis='x', rotation=45)
    ax3.grid(True, alpha=0.3)
    
    # Plot 4: Total genes vs significant
    ax4 = axes[1, 1]
    ax4.scatter(summary_df['Total_Genes'], summary_df['Significant'], 
                s=100, alpha=0.6, c='purple')
    ax4.set_xlabel('Total Genes', fontsize=12)
    ax4.set_ylabel('Significant Genes', fontsize=12)
    ax4.set_title('Significant vs Total Genes', fontsize=14)
    
    # Add labels to points
    for _, row in summary_df.iterrows():
        ax4.annotate(row['Dataset'], (row['Total_Genes'], row['Significant']),
                    fontsize=8, alpha=0.7)
    ax4.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(output_dir / 'summary_plots.png', dpi=300)
    plt.close()
    
    return summary_df

# Load all results
print("\nLoading DE results...")
all_results = {}
for de_file in de_files:
    gse_id = de_file.stem.replace('_DE_results', '')
    results = pd.read_csv(de_file)
    results['Dataset'] = gse_id
    all_results[gse_id] = results
    print(f"  Loaded {gse_id}: {len(results)} genes")

# Create volcano plots
print("\nCreating volcano plots...")
volcano_dir = OUTPUT_DIR / "volcano_plots"
volcano_dir.mkdir(exist_ok=True)

for gse_id, results in all_results.items():
    n_sig = len(results[results['adj_p_value'] < 0.05])
    if n_sig > 0:
        volcano_file = create_volcano_plot(results, gse_id, volcano_dir)
        print(f"  [OK] {gse_id}: {n_sig} significant genes, saved to {volcano_file}")
    else:
        print(f"  [WARN] {gse_id}: No significant genes, skipping volcano plot")

# Create combined results
print("\nCreating combined results...")
combined_df = pd.concat([df for df in all_results.values()], ignore_index=True)

# Create heatmap
print("Creating heatmap...")
heatmap_data = create_heatmap(combined_df, OUTPUT_DIR)

# Create summary plots
print("Creating summary plots...")
summary_df = create_summary_plots(all_results, OUTPUT_DIR)

# Save top genes
print("\nSaving top genes...")
top_genes = combined_df[combined_df['adj_p_value'] < 0.05].groupby('Probe').agg({
    'logFC': 'mean',
    'adj_p_value': 'min',
    'Dataset': lambda x: len(x.unique())
}).sort_values('logFC', key=lambda x: x.abs(), ascending=False).head(50)

# Reset index to make Probe a column
top_genes = top_genes.reset_index()
top_genes.columns = ['Probe', 'mean_logFC', 'min_adj_p', 'n_datasets']

top_genes_file = OUTPUT_DIR / 'top_50_genes.csv'
top_genes.to_csv(top_genes_file, index=False)
print(f"  [OK] Top 50 genes saved: {top_genes_file}")

# Create final report
print("\nCreating final report...")
report_file = OUTPUT_DIR / 'DE_analysis_report.txt'
with open(report_file, 'w', encoding='utf-8') as f:
    f.write("="*80 + "\n")
    f.write("DIFFERENTIAL EXPRESSION ANALYSIS REPORT\n")
    f.write("="*80 + "\n\n")
    
    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Total Datasets Analyzed: {len(all_results)}\n\n")
    
    f.write("="*80 + "\n")
    f.write("SUMMARY STATISTICS\n")
    f.write("="*80 + "\n\n")
    
    # Summary table
    f.write(summary_df.to_string(index=False))
    f.write("\n\n")
    
    f.write("="*80 + "\n")
    f.write("TOP 10 GENES BY EFFECT SIZE\n")
    f.write("="*80 + "\n\n")
    
    # Top 10 genes with biological annotation (using correct column names)
    top10 = top_genes.head(10)
    f.write(top10[['Probe', 'mean_logFC', 'min_adj_p', 'n_datasets']].to_string(index=False))
    f.write("\n\n")
    
    # Add biological interpretation for known genes
    f.write("\n" + "="*80 + "\n")
    f.write("BIOLOGICAL INTERPRETATION\n")
    f.write("="*80 + "\n\n")
    
    # Map some common genes if they appear
    gene_mapping = {
        'GFAP': 'Astrocyte activation (neuroinflammation)',
        'GAP43': 'Neuronal growth/plasticity',
        'SYT1': 'Synaptic function',
        'CALM1': 'Calcium signaling',
        'CXCR4': 'Neuroinflammation',
        'TGFB1': 'Neuroinflammation',
        'ITGB1': 'Cell adhesion',
        'VSNL1': 'Calcium signaling in neurons',
        'MDH1': 'Energy metabolism',
        'NDUFA4': 'Mitochondrial function',
        'BEX1': 'Neuronal function',
        'SLC12A5': 'GABAergic neurotransmission',
        'AEBP1': 'Inflammatory response',
        'IER3': 'Apoptosis/stress response',
        'ACADL': 'Fatty acid metabolism',
        'DECR1': 'Fatty acid metabolism',
        'HEXIM1': 'Cell cycle regulation',
        'HIST1H2AJ': 'Epigenetic regulation',
        'TCEB3B': 'Transcription regulation'
    }
    
    found_genes = []
    for _, row in top10.iterrows():
        probe = str(row['Probe'])  # Convert to string to handle ints
        # Check if probe matches any known gene (case insensitive)
        for gene, function in gene_mapping.items():
            if gene.lower() in probe.lower():
                found_genes.append(f"  - {probe} (related to {gene}): {function}")
                break
    
    if found_genes:
        f.write("Known dementia-related genes in top 10:\n")
        for gene_info in found_genes:
            f.write(f"{gene_info}\n")
    else:
        f.write("No known dementia genes found in top 10.\n")
        f.write("These may be novel genes or probes that need further annotation.\n")
        f.write("\nTop 10 probes:\n")
        for _, row in top10.iterrows():
            f.write(f"  - {row['Probe']}: logFC = {row['mean_logFC']:.3f}, p = {row['min_adj_p']:.2e}\n")
    
    f.write("\n" + "="*80 + "\n")
    f.write("QUALITY ASSESSMENT\n")
    f.write("="*80 + "\n\n")
    
    # Identify datasets with issues
    problematic = summary_df[summary_df['Significant'] < 100]
    good = summary_df[summary_df['Significant'] >= 100]
    
    if len(good) > 0:
        f.write("[PASS] Datasets with good results (>100 significant genes):\n")
        for _, row in good.iterrows():
            f.write(f"  - {row['Dataset']}: {row['Significant']} significant genes\n")
    
    if len(problematic) > 0:
        f.write("\n[WARN] Datasets with low number of significant genes (< 100):\n")
        for _, row in problematic.iterrows():
            f.write(f"  - {row['Dataset']}: {row['Significant']} significant genes\n")
        f.write("\nPossible reasons:\n")
        f.write("  - Too few samples\n")
        f.write("  - Batch effects\n")
        f.write("  - Different tissue types\n")
        f.write("  - Technical issues\n")
        f.write("  - Heterogeneous patient populations\n")
    
    # Recommendations
    f.write("\n" + "="*80 + "\n")
    f.write("RECOMMENDATIONS FOR FURTHER ANALYSIS\n")
    f.write("="*80 + "\n\n")
    
    good_datasets = good['Dataset'].tolist()
    if good_datasets:
        f.write("[RECOMMENDED] Use these datasets for ML/DL analysis:\n")
        for ds in good_datasets:
            f.write(f"  - {ds}\n")
        f.write(f"\nTotal: {len(good_datasets)} datasets with strong signal\n")
        
        # List datasets to exclude
        problematic_datasets = problematic['Dataset'].tolist()
        if problematic_datasets:
            f.write("\n[EXCLUDE] Datasets to exclude from ML analysis:\n")
            for ds in problematic_datasets:
                f.write(f"  - {ds}\n")
    else:
        f.write("No datasets showed strong differential expression.\n")
        f.write("Consider:\n")
        f.write("  1. Checking sample quality\n")
        f.write("  2. Using different normalization methods\n")
        f.write("  3. Including more samples\n")

print(f"  [OK] Report saved: {report_file}")

print("\n" + "="*80)
print("STEP 7 COMPLETE!")
print("="*80)
print(f"\nOutput saved to: {OUTPUT_DIR}")
print("\nGenerated files:")
print(f"  - Volcano plots: {volcano_dir}/")
print(f"  - Heatmap: top_genes_heatmap.png")
print(f"  - Summary plots: summary_plots.png")
print(f"  - Top 50 genes: top_50_genes.csv")
print(f"  - Report: DE_analysis_report.txt")
print("="*80)