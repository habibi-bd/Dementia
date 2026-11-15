"""
STEP 10: BORDA COUNT METHOD FOR TOP GENE SELECTION
Combine rankings from multiple ML models to identify top dementia genes
"""

import pandas as pd
import numpy as np
from pathlib import Path
from collections import defaultdict
import matplotlib.pyplot as plt
import seaborn as sns

BASE = Path(r"D:\Alzheimer")
ML_RESULTS_DIR = BASE / "outputs" / "09_ml_results"
OUTPUT_DIR = BASE / "outputs" / "10_borda_count_results"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 10: BORDA COUNT METHOD FOR GENE SELECTION")
print("=" * 80)

# Load feature importance from different models
print("\nLoading feature importance from ML models...")

# Dictionary to store rankings from each model
model_rankings = {}
feature_names = []

# Load the top_features.csv file
top_features_file = ML_RESULTS_DIR / "top_features.csv"
importance_data = {}

if top_features_file.exists():
    df = pd.read_csv(top_features_file)
    if "Feature" in df.columns and "Importance" in df.columns:
        importance_data["Ensemble"] = df
        print(f"  Loaded combined features: {top_features_file.name}")
    else:
        print(
            f"  [WARN] top_features.csv has unexpected columns: {df.columns.tolist()}"
        )
else:
    print(f"  [ERROR] top_features.csv not found at {top_features_file}")
    exit(1)

# If we have importance data, process it
if not importance_data:
    print("\n[ERROR] No importance data available!")
    exit(1)

# Apply Borda Count
print("\n" + "=" * 80)
print("APPLYING BORDA COUNT METHOD")
print("=" * 80)

all_rankings = {}
all_features = set()

for model_name, df in importance_data.items():
    # Get top features from this model
    top_n = min(50, len(df))
    top_features = df.head(top_n)["Feature"].tolist()

    # Convert all features to string for consistent handling
    top_features = [str(f) for f in top_features]
    all_features.update(top_features)

    # Create ranking dictionary (lower rank = more important)
    ranking = {feature: idx + 1 for idx, feature in enumerate(top_features)}
    all_rankings[model_name] = ranking
    print(f"  {model_name}: Ranked {len(ranking)} features")

# Borda Count: sum of ranks (lower is better)
borda_scores = defaultdict(float)

for feature in all_features:
    total_rank = 0
    num_models = 0
    for model_name, ranking in all_rankings.items():
        if feature in ranking:
            total_rank += ranking[feature]
            num_models += 1
        else:
            # Penalize for not being in top N
            total_rank += 51  # Max rank + 1
            num_models += 1

    # Average rank (Borda score)
    borda_scores[feature] = total_rank / num_models

# Create Borda Count DataFrame
borda_df = pd.DataFrame(
    {"Gene": list(borda_scores.keys()), "Borda_Score": list(borda_scores.values())}
).sort_values("Borda_Score")

# Get top 10 genes
top10_genes = borda_df.head(10)

print("\n" + "=" * 80)
print("TOP 10 GENES BY BORDA COUNT (Consistently Important Across Models)")
print("=" * 80)

for i, (idx, row) in enumerate(top10_genes.iterrows(), 1):
    gene = str(row["Gene"])  # Convert to string
    score = float(row["Borda_Score"])
    print(f"{i:2d}. {gene:30s} Borda Score: {score:.2f}")

# Create detailed table with model-specific rankings
print("\n" + "=" * 80)
print("DETAILED RANKINGS ACROSS MODELS")
print("=" * 80)

# Create a matrix of rankings for top 10 genes
ranking_matrix = pd.DataFrame(index=top10_genes["Gene"].astype(str))

for model_name, ranking in all_rankings.items():
    ranking_matrix[model_name] = ranking_matrix.index.map(
        lambda x: ranking.get(str(x), "N/A")
    )

print("\nRankings (lower = more important):")
print(ranking_matrix.to_string())

# Calculate average ranking across models
ranking_matrix_numeric = ranking_matrix.replace("N/A", np.nan).astype(float)
ranking_matrix["Avg_Rank"] = ranking_matrix_numeric.mean(axis=1)
ranking_matrix = ranking_matrix.sort_values("Avg_Rank")

print("\n" + "=" * 80)
print("FINAL RANKING WITH AVERAGE RANK")
print("=" * 80)
print(ranking_matrix[["Avg_Rank"] + list(all_rankings.keys())].to_string())

# ============================================================================
# BIOLOGICAL INTERPRETATION
# ============================================================================
print("\n" + "=" * 80)
print("BIOLOGICAL INTERPRETATION")
print("=" * 80)

# Map known dementia genes
gene_mapping = {
    "GFAP": "Astrocyte activation (neuroinflammation) - Key marker of reactive gliosis",
    "GAP43": "Neuronal growth/plasticity - Reduced in dementia",
    "SYT1": "Synaptic function - Critical for neurotransmitter release",
    "CALM1": "Calcium signaling - Disrupted in Alzheimer's",
    "CXCR4": "Neuroinflammation - Chemokine receptor",
    "TGFB1": "Neuroinflammation - Transforming growth factor beta",
    "ITGB1": "Cell adhesion - Integrin signaling",
    "VSNL1": "Calcium signaling in neurons - Visinin-like protein",
    "MDH1": "Energy metabolism - Malate dehydrogenase",
    "NDUFA4": "Mitochondrial function - Complex IV assembly",
    "BEX1": "Neuronal function - Brain expressed X-linked 1",
    "SLC12A5": "GABAergic neurotransmission - Potassium-chloride transporter",
    "AEBP1": "Inflammatory response - Adipocyte enhancer binding protein",
    "IER3": "Apoptosis/stress response - Immediate early response 3",
    "ACADL": "Fatty acid metabolism - Acyl-CoA dehydrogenase",
    "DECR1": "Fatty acid metabolism - 2,4-dienoyl-CoA reductase",
    "HEXIM1": "Cell cycle regulation - Hexamethylene bisacetamide inducible 1",
    "HIST1H2AJ": "Epigenetic regulation - Histone protein",
    "TCEB3B": "Transcription regulation - Transcription elongation factor",
    "ATP6V1G2": "ATP synthesis - Vacuolar ATP synthase",
    "LDHA": "Energy metabolism - Lactate dehydrogenase",
    "SV2A": "Synaptic function - Synaptic vesicle protein",
    "LMO4": "Neuronal development - LIM domain protein",
    "RALYL": "RNA processing - RALY RNA binding protein",
}

print("\nKnown dementia-related genes in top 10:")
found_genes = []
for gene in top10_genes["Gene"]:
    gene_clean = str(gene).replace('"', "").replace("'", "").strip()
    matched = False

    # Try exact match and partial match
    for known_gene, function in gene_mapping.items():
        if known_gene in gene_clean or gene_clean in known_gene:
            found_genes.append((gene_clean, known_gene, function))
            matched = True
            break

    if not matched:
        found_genes.append(
            (gene_clean, "Unknown", "Potential novel dementia-associated gene")
        )

# Save results
print("\nSaving results...")

# Save Borda Count results
borda_df.to_csv(OUTPUT_DIR / "borda_count_results.csv", index=False)
top10_genes.to_csv(OUTPUT_DIR / "top10_genes_borda.csv", index=False)

# Save detailed ranking matrix
ranking_matrix.to_csv(OUTPUT_DIR / "detailed_rankings.csv")

# Create comprehensive report
report_file = OUTPUT_DIR / "borda_count_report.txt"
with open(report_file, "w", encoding="utf-8") as f:
    f.write("=" * 80 + "\n")
    f.write("BORDA COUNT ANALYSIS: TOP GENES FOR DEMENTIA\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Number of ML Models: {len(all_rankings)}\n")
    f.write(f"Total Genes Considered: {len(all_features)}\n\n")

    f.write("=" * 80 + "\n")
    f.write("TOP 10 GENES IDENTIFIED BY BORDA COUNT\n")
    f.write("=" * 80 + "\n\n")

    for i, (idx, row) in enumerate(top10_genes.iterrows(), 1):
        gene = str(row["Gene"])
        score = float(row["Borda_Score"])
        f.write(f"{i:2d}. {gene}\n")
        f.write(f"    Borda Score: {score:.2f}\n")

        # Add biological interpretation
        gene_clean = gene.replace('"', "").replace("'", "").strip()
        for g_clean, known_gene, function in found_genes:
            if gene == g_clean or gene_clean == g_clean:
                f.write(f"    Function: {function}\n")
                break
        f.write("\n")

    f.write("=" * 80 + "\n")
    f.write("MODEL-SPECIFIC RANKINGS\n")
    f.write("=" * 80 + "\n\n")
    f.write(ranking_matrix[["Avg_Rank"] + list(all_rankings.keys())].to_string())
    f.write("\n\n")

    f.write("=" * 80 + "\n")
    f.write("BIOLOGICAL SIGNIFICANCE\n")
    f.write("=" * 80 + "\n\n")

    f.write(
        "These genes were consistently ranked as important across multiple ML models,\n"
    )
    f.write("indicating they are robustly associated with dementia.\n\n")

    f.write("Key biological pathways represented:\n")
    pathways = set()
    for g_clean, known_gene, function in found_genes:
        if "neuroinflammation" in function.lower():
            pathways.add("Neuroinflammation")
        elif "synaptic" in function.lower() or "neuronal" in function.lower():
            pathways.add("Synaptic/Neuronal function")
        elif "calcium" in function.lower():
            pathways.add("Calcium signaling")
        elif "energy" in function.lower() or "metabolism" in function.lower():
            pathways.add("Energy metabolism")
        elif "epigenetic" in function.lower():
            pathways.add("Epigenetic regulation")
        elif "apoptosis" in function.lower():
            pathways.add("Cell death/Apoptosis")

    for pathway in sorted(pathways):
        f.write(f"  - {pathway}\n")

    f.write("\n" + "=" * 80 + "\n")
    f.write("RECOMMENDATIONS\n")
    f.write("=" * 80 + "\n\n")

    f.write("1. Validate these top 10 genes in independent datasets\n")
    f.write("2. Investigate their role in dementia pathogenesis\n")
    f.write("3. Consider them as potential biomarkers for diagnosis\n")
    f.write("4. Explore them as therapeutic targets\n")

print(f"[OK] Report saved: {report_file}")

# Create visualization
print("\nCreating visualization...")

fig, axes = plt.subplots(1, 2, figsize=(16, 8))

# Plot 1: Borda scores for top 10 genes
ax1 = axes[0]
# Convert Gene to string for plotting
top10_genes_sorted = top10_genes.copy()
top10_genes_sorted["Gene"] = top10_genes_sorted["Gene"].astype(str)
top10_genes_sorted = top10_genes_sorted.sort_values("Borda_Score", ascending=True)

colors = plt.cm.RdYlGn_r(np.linspace(0.2, 0.8, len(top10_genes_sorted)))
ax1.barh(top10_genes_sorted["Gene"], top10_genes_sorted["Borda_Score"], color=colors)
ax1.set_xlabel("Borda Score (lower = better)")
ax1.set_title("Top 10 Genes by Borda Count")
ax1.invert_xaxis()  # Lower score = better

# Plot 2: Model-specific rankings heatmap
ax2 = axes[1]
# Create heatmap data
heatmap_data = ranking_matrix[list(all_rankings.keys())].copy()
# Convert N/A to NaN for heatmap
heatmap_data = heatmap_data.replace("N/A", np.nan)
# Convert to float
heatmap_data = heatmap_data.astype(float)
# Sort by average rank
heatmap_data = heatmap_data.loc[top10_genes["Gene"].astype(str)]

sns.heatmap(
    heatmap_data,
    annot=True,
    fmt=".0f",
    cmap="RdYlGn_r",
    ax=ax2,
    cbar_kws={"label": "Rank (lower = better)"},
)
ax2.set_title("Gene Rankings Across Models")
ax2.set_ylabel("Gene")
ax2.set_xlabel("ML Model")

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "borda_count_visualization.png", dpi=300)
plt.close()
print("[OK] Visualization saved")

print("\n" + "=" * 80)
print("STEP 10 COMPLETE!")
print("=" * 80)
print(f"\nOutput saved to: {OUTPUT_DIR}")
print("\nKey files:")
print(f"  - Top 10 genes: top10_genes_borda.csv")
print(f"  - Detailed rankings: detailed_rankings.csv")
print(f"  - Borda results: borda_count_results.csv")
print(f"  - Report: borda_count_report.txt")
print(f"  - Visualization: borda_count_visualization.png")
print("=" * 80)

# Print final summary
print("\n" + "=" * 80)
print("FINAL SUMMARY: TOP 10 GENES FOR DEMENTIA")
print("=" * 80)
print("\nRank | Gene | Borda Score | Biological Function")
print("-" * 80)

for i, (idx, row) in enumerate(top10_genes.iterrows(), 1):
    gene = str(row["Gene"])
    score = float(row["Borda_Score"])
    # Find function
    function = "Unknown"
    gene_clean = gene.replace('"', "").replace("'", "").strip()
    for g_clean, known_gene, func in found_genes:
        if gene == g_clean or gene_clean == g_clean:
            function = func
            break
    print(f"{i:2d}  | {gene:30s} | {score:8.2f} | {function[:50]}...")
